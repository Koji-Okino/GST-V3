"""Second proof of the projection in (3) by strict Fourier-Motzkin elimination."""
import limit
from itertools import combinations, product
from math import gcd
from sympy import Matrix

LETTERS = 'ABFGHIJKLMNO'
QUAD = 'FHIJLNO'
ORDERS = {0: ('AGNkIbM','IN'), 1: ('AGNkbMi','IN'), 22: ('AlGkNbM','LN')}

def signs(v):
    a,b,c,d,e = v
    return tuple((x>0)-(x<0) for x in (a,b,a+b,a+c,a+d,a+e,b+c,b+d,b+e,c+d,c+e,d+e))

def primitive(t):
    t = tuple(t)
    d = gcd(*t) or 1
    return tuple(a//d for a in t)

def patterns():
    # Every extreme ray in a closed sign cone is an intersection line
    # of three independent kernels. Compute primitive vectors by cofactors.
    M = Matrix([[1,0,0,0,0], [0,1,0,0,0]] +
               [[int(i in pair) for i in range(5)] for pair in combinations(range(5),2)])
    rays = set()
    for triple in combinations(range(12),3):
        R = Matrix([[1]*5]).col_join(M[list(triple),:])
        v = primitive((-1)**j * int(R[:,[k for k in range(5) if k!=j]].det()) for j in range(5))
        if any(v):
            assert (R*Matrix(v)).is_zero_matrix
            rays.add(max(v,tuple(-i for i in v)))
    assert len(rays)==45 and max(abs(x) for v in rays for x in v)==2
    # Choose a basis from the extreme rays spanning each sign cone.
    # Adding its at most four primitive vectors preserves every strict
    # sign, as a form zero on this basis is zero on the whole cone.
    out = set()
    for u in product(range(-8,9),repeat=4):
        v = u+(-sum(u),)
        if abs(v[4])<=8 and v>tuple(-i for i in v):
            s = signs(v)
            out.add(max(s,tuple(-i for i in s)))
    assert len(out)==736
    return out

def chart(word,doubles,pole,patterns):
    k = word.upper().index(pole)
    labels = word[k+1:]+word[:k].swapcase()
    marks = labels.upper()
    missing = [x for x in QUAD if x not in doubles]
    for sig in patterns:
        b = dict(zip(LETTERS,sig))
        if not b[pole]:
            continue
        real = [x for x in marks if not b[x] for _ in range(1+(x in doubles))]
        e = 9-len(real)-2*sum(not b[x] for x in missing)
        # Use monic invisible factors. On the right the original
        # polynomial has the sign opposite to that at the left end.
        right = b[pole]*(1 if word[k].islower() else -1)
        seq = [(6,right)]
        for j in reversed(range(6)):
            if b[marks[j]]:
                parity = sum(marks.index(x)>j for x in real)
                seq.append((j,b[marks[j]]*(-1)**(parity+labels[j].islower())))
        seq.append((-1,right*(-1)**e))
        roots = [(t,u) for (u,h),(t,l) in zip(seq,seq[1:]) if h!=l]
        assert e>=len(roots) and (e-len(roots))%2==0
        if e>len(roots):
            continue
        # S - sum of invisible roots is the residual sum.
        a = [-int(not b[x]) for x in missing]+[1]
        for side in [0,1]:
            ends = [pair[side] for pair in roots]
            if -1 in ends or 6 in ends:
                continue
            pts = [marks.index(x) for x in real]+ends
            # The leftmost coordinate can be set to zero by translation.
            c = [-sum(j>i for j in pts) for i in range(5)]
            yield tuple((-1)**side*i for i in a+c), bool(roots)

def eliminate(rows):
    # Each pair encodes a dot product > 0 (strict) or >= 0 (weak).
    # Equalities enter as two weak inequalities.
    # First use any available equality as a pivot. Otherwise compare
    # each lower bound with every upper bound. This is exact because
    # finitely many bounds that pass all pair comparisons admit a
    # common value, also when one side is missing.
    for k in reversed(range(6)):
        eq = [a for a,s in rows if not s and any(a[:k+1])]
        if eq:
            pivot = min(eq)
            j = next(j for j in range(k+1) if pivot[j])
            if pivot[j]<0: pivot = tuple(-i for i in pivot)
            assert (pivot,False) in rows and (tuple(-i for i in pivot),False) in rows
            out = set()
            for a,s in rows:
                v = primitive(pivot[j]*a[i]-a[j]*pivot[i] for i in range(len(a)) if i!=j)
                if any(v) or s: out.add((v,s))
            rows = out
            continue
        j = min(range(k+1),key=lambda j:sum(a[j]>0 for a,_ in rows)*sum(a[j]<0 for a,_ in rows))
        def omit(v):
            return v[:j]+v[j+1:]
        out = {(omit(a),s) for a,s in rows if not a[j]}
        for a,s in rows:
            if a[j]<=0: continue
            for b,t in rows:
                if b[j]>=0: continue
                v = primitive(a[j]*y-b[j]*x for x,y in zip(omit(a),omit(b)))
                if any(v) or s or t:
                    out.add((v,s or t))
        rows = out
    return sorted(rows)

def check(result,tests):
    # Every claimed inequality occurs. Every output row is a nonzero
    # nonnegative rational combination of claimed rows and positive gaps.
    assert all((c,True) in result for c in tests)
    assert all(any(c) and strict for c,strict in result)
    pending = {c for c,_ in result if min(c)<0}
    rows = tests+[tuple(int(i==j) for j in range(5)) for i in range(5)]
    for basis in combinations(rows,5):
        if not pending:
            break
        B = Matrix(basis).T
        if not B.det():
            continue
        inv = B.inv()
        for c in list(pending):
            x = inv*Matrix(c)
            if min(x)>=0:
                assert B*x==Matrix(c) and max(x)>0
                pending.remove(c)
    assert not pending

if __name__=='__main__':
    tests = {0:[(2,0,-1,0,2)],
             1:[(0,-1,1,2,1),(-2,-2,2,2,3),(-1,0,2,0,2)],
             22:[(-2,3,8,3,2),(4,2,-2,0,3),(4,-1,1,0,2)]}
    found=patterns()
    print('45 intersection lines. Box of radius 8 covers all 736 patterns up to sign.')
    for i,(word,doubles) in ORDERS.items():
        for Q in doubles:
            rows=set(chart(word,doubles,Q,found))
            result=eliminate(rows)
            target = [] if Q=='N' else tests[i]
            check(result,target)
            print(f'Order {i}, pole {Q}. From {len(rows)} bounds to {len(result)} strict inequalities.')
            print(f'Equivalent on positive gaps to {len(target)} rows of (3).')
