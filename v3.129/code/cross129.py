"""Exact verification of the two cross-chart restrictions in each order."""
import limit
from itertools import product
from math import gcd
from sympy import Matrix, Rational, symbols

ORDER = {0: ('AGNkIbM','IN'), 1: ('AGNkbMi','IN'), 22: ('AlGkNbM','LN')}
TESTS = {0:[(2,0,-1,0,2)],
         1:[(0,-1,1,2,1),(-2,-2,2,2,3),(-1,0,2,0,2)],
         22:[(-2,3,8,3,2),(4,2,-2,0,3),(4,-1,1,0,2)]}
WITNESSES = {0: [(1,8,5,1,2),(1,1,5,1,3)],
             1: [(7,2,3,5,1),(27,3,31,5,1)],
             22:[(1,2,1,1,1),(3,2,1,1,1)]}
MARKS = 'ABGKM'
PAIRS = 'FHIJLNO'
LABELS = 'ABFGHIJKLMNO'
VECTORS = [v for v in product(range(-2,3),repeat=5)
           if sum(v)==0 and gcd(*v)==1 and v>tuple(-x for x in v)]
assert len(VECTORS)==165
Z = symbols('z:90')

def bounds(i,X,second):
    A,B,G,K,M = X
    if i!=22:
        if not second:
            return A-G+2*K+M-B, 3*A-3*B+G+2*K+3*M
        E = B if i==0 else 0
        return 2*A+B-K-G-E, K+M+E+G
    if not second:
        return B-G+2*K, G-K+B+M
    return (G+K+M+A,)

def chart(i,second):
    word,doubles = ORDER[i]
    k = word.upper().index(doubles[second])
    return word[k+1:]+word[:k].swapcase()

def equations(i,second):
    # Recreate invisible sets and all forced intervals for the rows used.
    word,doubles = ORDER[i]
    pole = doubles[second]
    signed = chart(i,second)
    ids = ([0,2,12,13,59,61] if second else
           [0,3,11,12,61,65,75,84] if i==22 else [0,3,11,13,55,59,75,80])
    missing = [c for c in PAIRS if c not in doubles]
    X = symbols('A B G K M')
    x = dict(zip(MARKS,X))
    x[doubles[1-second]]=0
    rows,intervals = [],{}
    for j in ids:
        a,b,c,d,e = VECTORS[j]
        values = dict(zip(LABELS,(a,b,a+b,a+c,a+d,a+e,b+c,b+d,b+e,c+d,c+e,d+e)))
        assert values[pole]
        invis = {t for t in LABELS if not values[t]}
        degree = 9-sum(1+(t in PAIRS) for t in invis)
        lead = values[pole]*(-1)**word[word.upper().index(pole)].islower()
        seq = [(None,lead)]
        parity = 1
        for t in signed:
            key=t.upper()
            if values[key]:
                seq.append((key,parity*values[key]*(-1)**t.islower()))
            elif key in MARKS:
                parity = -parity
        seq.append((None,lead*(-1)**degree))
        gaps = [(u,v) for (u,p),(v,q) in zip(seq,seq[1:]) if p*q<0]
        assert len(gaps)==degree
        if gaps:
            intervals[j]=gaps
        real = sum(x[t] for t in MARKS if t in invis)
        rows.append([int(t in invis) for t in missing]+[-1,real+(Z[j] if degree else 0)])
    if i!=22:
        # Row 13 is visible at both poles and has one residual root.
        # Its interval excludes zero, so the second coordinate is -1/z13.
        left = ('I' if second else None) if i==1 else 'B'
        assert intervals[13]==[(left,'G')]
        assert (signed.upper().index('G')>signed.upper().index('I') if second
                else signed.upper().index('G')<signed.upper().index('N'))
    W = Matrix(rows)
    assert W[:,:6].rank()==6
    if i!=22:
        coordinates = [('O',2),('H',2)]
        slacks = ({'O':[(13,0),(59,0),(61,0)], 'H':[(13,0),(59,1),(61,0)]}
                  if second else {'O':[(13,1),(59,0),(75,0)], 'H':[(13,1)]*3+[(59,0),(75,0)]})
    else:
        coordinates = [('H',2)] if second else [('H',3),('H',1)]
        slacks = ([[(13,1),(59,0),(61,1)]] if second else
                  [[(11,1)]*2+[(61,1),(65,1)], [(84,1)]])
    if i!=22:
        slacks=[slacks[letter] for letter,_ in coordinates]
    right = bounds(i,X,second)
    assert len(coordinates)==len(slacks)==len(right)
    coeffs = ([[-1,2,0,1,0,-1,-1,0],[-1,2,0,3,0,-1,-1,-2]] if pole=='I' else
              [[-1,-1,2,-2,1,1,0,0],[1,-1,0,-1,0,0,0,1]] if pole=='L' else
              [[0,0,-1,1,-1,1]] if i==22 else
              [[0,2,1,-1,-1,-1],[0,0,1,-1,1,-1]])
    assert len(coeffs)==len(coordinates)
    for (letter,mult),bound,sides,expected in zip(coordinates,right,slacks,coeffs):
        slack=0
        for j,side in sides:
            end=sum(x[pair[side]] for pair in intervals[j])
            slack+=(-1)**side*(Z[j]-end)
        # Express bound - multiple*sum - slack as an exact combination
        # of the common-root-sum equations. The H bound at N for IN is lower.
        sign = -1 if second and i!=22 and letter=='H' else 1
        terms = [-sign*mult*int(c==letter) for c in missing]+[0,sign*bound-slack]
        def expand(row):
            p=row[-1].expand()
            return list(row[:-1])+[p.coeff(t) for t in X+tuple(Z[j] for j in intervals)]
        full = Matrix([expand(row) for row in rows])
        target = Matrix(expand(terms))
        coeff = full.T.gauss_jordan_solve(target)[0]
        assert list(coeff)==expected
        assert (coeff.T*W-Matrix([terms])).applyfunc(lambda p:p.expand()).is_zero_matrix
    print('Order',i,'pole',pole,'verified strict bounds',len(right))

def witness(i,d):
    assert min(d)>0 and all(sum(a*b for a,b in zip(d,c))>0 for c in TESTS[i])
    order = chart(i,0).upper()
    x = dict(zip(order,[sum(d[:j]) for j in range(6)]))
    X = [x[t]-x['N'] for t in MARKS]
    Y = [Rational(-1,t) for t in X]
    P,H = bounds(i,X,0)
    if i==22:
        Q, = bounds(i,Y,1)
        return max(P,Q)>0, max(H,Q)>0
    Q,R = bounds(i,Y,1)
    E = Y[1] if i==0 else 0
    C,D = 3*X[2]-H, R-E
    t = max(C,0)*max(D,0)
    # For nonnegative t, t < (4-sqrt(3))^2 iff
    # 19-t is positive and (19-t)^2 exceeds 192.
    return max(P,Q)>0, (19-t>0 and (19-t)**2>192)

if __name__=='__main__':
    for i in ORDER:
        for second in (0,1):
            equations(i,second)
        for j,d in enumerate(WITNESSES[i]):
            assert witness(i,d)==(j!=0,j!=1)
        assert witness(i,(1,1,1,1,1))==(True,True)
        print('Both omission witnesses and equal gaps verified.')
