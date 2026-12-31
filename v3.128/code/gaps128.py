"""Project the sign and common-root-sum conditions for all real contrasts."""
import limit
from itertools import combinations, product
from math import gcd
from sympy import Matrix

BLOCK = dict(zip("ABFGHIJKLMNO", "1 2 12 13 14 15 23 24 25 34 35 45".split()))
QUADS = "FHIJLNO"
# Coordinates of the first four entries of v, with v_5 eliminated.
H = Matrix([[int(str(i) in block)-int("5" in block) for i in range(1,5)]
            for block in BLOCK.values()])
assert H.rank() == 4
ORDERS = {0: ("AGNkIbM", "IN"), 1: ("AGNkbMi", "IN"), 22: ("AlGkNbM", "LN")}
EXPECTED = {0: (10, 10), 1: (8, 8), 22: (8, 9)}
ACTIVE = {"I": [0,3,11,13,55,59,75,80], "L": [0,3,11,12,61,65,75,84],
          "N": [0,2,12,13,59,61]}
LEFT = {"I": [[1,0,-2,1,0,-1,1,0],[0,-2,2,-3,1,1,0,1]],
        "L": [[1,-2,-2,-1,-1,2,3,0],[4,-2,-2,-1,-1,-1,0,3]]}
# Primitive inequalities and witnesses to irredundancy.
TESTS = {
    0: [((2,0,-1,0,2), (1,1,5,1,1))],
    1: [((0,-1,1,2,1), (1,11,1,1,7)),
        ((-2,-2,2,2,3), (1,3,1,1,1)),
        ((-1,0,2,0,2), (5,1,1,4,1))],
    22: [((-2,3,8,3,2), (9,1,1,1,1)),
         ((4,2,-2,0,3), (1,1,5,1,1)),
         ((4,-1,1,0,2), (1,8,1,1,1))]}

def signs(v):
    return tuple(0 if x == 0 else (1 if x > 0 else -1) for x in v)

def neg(v):
    return tuple(-x for x in v)

def all_patterns():
    generators = set()
    for triple in combinations(range(12),3):
        basis = H[list(triple),:].nullspace()
        if len(basis) == 1:
            sig = signs(H*basis[0])
            generators.update((sig,neg(sig)))
    found = set(generators)
    stack = list(found)
    while stack:
        v = stack.pop()
        for u in generators:
            if any(x*y < 0 for x,y in zip(u,v)):
                continue
            z = tuple(x or y for x,y in zip(u,v))
            if z not in found:
                found.add(z)
                stack.append(z)
    reps = sorted(v for v in found if v > neg(v))
    assert (len(generators),len(found),len(reps)) == (90,1472,736)
    assert all(neg(v) in found for v in found)
    print("Oriented generators 90, nonzero sign patterns 1472, up to sign 736.")
    return reps

def indices():
    # Numbering of the 165 contrasts from v3.126.
    vectors = [v for v in product(range(-2,3),repeat=5) if sum(v)==0
               and gcd(*v)==1 and v>neg(v)]
    assert len(vectors)==165
    mapping = {}
    for j,v in enumerate(vectors):
        sig = signs(H*Matrix(v[:4]))
        mapping.setdefault(max(sig,neg(sig)),[]).append(j)
    return mapping

def rows(word,doubles,pole,patterns,mapping):
    cut = word.upper().index(pole)
    chart = word[cut+1:]+word[:cut].swapcase()
    order = chart.upper()
    filtered = {}
    saturated = 0
    for sig in patterns:
        b = dict(zip(BLOCK,sig))
        if not b[pole]:
            continue
        inv = "".join(c for c in BLOCK if not b[c])
        degree = 9-sum(1+(x in QUADS) for x in inv)
        assert degree >= 0
        first = b[pole]*(-1)**word[cut].islower()
        sequence = [(None,first)]
        parity = 1
        for letter in chart:
            x = letter.upper()
            if b[x]:
                sequence.append((x,parity*b[x]*(-1)**letter.islower()))
            elif x not in doubles:
                parity = -parity
        sequence.append((None,(-1)**degree*first))
        gaps = [(a,c) for (a,s),(c,t) in zip(sequence,sequence[1:]) if s*t<0]
        assert degree>=len(gaps) and (degree-len(gaps))%2==0
        if len(gaps)<degree:
            continue
        saturated += 1
        if gaps and gaps[0][0] is None and gaps[-1][1] is None:
            continue
        # Every retained pattern determines a unique contrast line.
        assert H[[i for i,x in enumerate(sig) if not x],:].rank()==3
        j, = mapping[sig]
        assert j not in filtered
        filtered[j] = (inv,gaps)
    assert sorted(filtered) == ACTIVE[pole]
    return order, [filtered[j] for j in ACTIVE[pole]], saturated

def projection(i,pole,doubles,order,data):
    unknown = [c for c in QUADS if c not in doubles]
    matrix = Matrix([[int(x in inv) for x in unknown]+[-1] for inv,gaps in data])
    assert matrix.rank()==6
    if pole == "N":
        assert matrix.rows==6
        return
    T = Matrix(LEFT[pole])
    assert T.rank()==2 and (T*matrix).is_zero_matrix
    free = [j for j,(_,gaps) in enumerate(data) if gaps]
    assert T[:,free].rank()==2
    normals = set()
    for j in free:
        u,v = map(int,T[:,j])
        g = gcd(u,v)
        assert g
        n = (v//g,-u//g)
        normals.update((n,neg(n)))
    finite = []
    for n in sorted(normals):
        coeff = list(map(int,Matrix([n])*T))
        # Maximize the negative signed sum. Positive coefficients choose
        # left endpoints in the sum before negation.
        terms = dict.fromkeys(order,0)
        unbounded = False
        for c,(inv,gaps) in zip(coeff,data):
            if not c:
                continue
            for x in order:
                if x in inv:
                    terms[x] -= c*(1+(x in doubles))
            for gap in gaps:
                end = gap[int(c<0)]
                if end is None:
                    unbounded = True
                    break
                terms[end] -= c
        if unbounded:
            continue
        assert sum(terms.values())==0
        raw = tuple(sum(terms[x] for x in order[j:]) for j in range(1,6))
        factor = gcd(*raw)
        assert factor>0
        finite.append(tuple(x//factor for x in raw))
    kept = [t for t,w in TESTS[i]]
    mixed = [t for t in finite if min(t)<0]
    redundant = [(4,1,-1,0,2)] if i==22 else []
    assert sorted(mixed)==sorted(kept+redundant)
    if redundant:
        assert all(2*x>=y for x,y in zip(redundant[0],kept[1]))
    assert (len(normals),len(finite))==(8,5)
    for t,w in TESTS[i]:
        assert min(w)>0
        for u in kept:
            value = sum(x*y for x,y in zip(u,w))
            assert (value<0 if u==t else value>0)
    assert all(sum(t)>0 for t in kept)
    print("Order",i,"chart",order,"normals",len(normals),"finite",len(finite),
          "mixed",len(mixed),"irredundant",len(kept))

def verify():
    patterns = all_patterns()
    mapping = indices()
    for i,(word,doubles) in ORDERS.items():
        for pole,total in zip(doubles,EXPECTED[i]):
            order,data,count = rows(word,doubles,pole,patterns,mapping)
            assert count==total
            projection(i,pole,doubles,order,data)
    print("Verified seven strict gap inequalities and seven omission witnesses.")
    print("In each N chart the six effective equations have rank six.")

if __name__ == "__main__":
    verify()
