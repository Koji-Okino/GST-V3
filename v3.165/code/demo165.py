"""Six-record reconstruction on two finite-field specializations.

The four coefficient rows below are F[:4] of v3.164 code/examples.py,
in increasing powers of x, reduced by its mod function at the two branch
values printed by classify. The fifth form is zero. All tests here are
over F_107. No missing divisor or tuple coefficient is used by recover.
"""
import limit
from functools import reduce
from itertools import combinations
from math import prod
from flint import nmod_mat, nmod_poly

P = 107
cases = {
    "A": (19, [
        [26,48,20,55,6,96,24,56,37,19],
        [49,0,8,103,44,49,52,90,61,95],
        [20,63,30,97,14,65,72,47,30,75],
        [69,8,59,62,66,102,27,87,42,7]]),
    "B": (62, [
        [99,74,100,92,92,91,30,63,17,57],
        [92,42,100,29,47,36,82,75,46,35],
        [87,19,71,15,61,63,1,63,48,14],
        [17,41,67,36,14,80,60,29,95,92]])
}

def poly(a):
    return nmod_poly(a,P)

def mat(a):
    return nmod_mat(a,P)

def coeff(f,n):
    return [int(f[i]) for i in range(n)]

def gcd(forms):
    return reduce(lambda a,b:a.gcd(b),forms)

def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**j * a * det([row[:j]+row[j+1:] for row in rows[1:]])
               for j,a in enumerate(rows[0]))

def recover(records, missing):
    # Form the transverse congruences and take a basis of nonics.
    rows = []
    D = prod(records.values())
    assert D.degree()==12
    for s,d in records.items():
        rem = [coeff(poly([0]*i+[1])%d,2) for i in range(10)]
        for block in (s, sorted(set(range(5))-set(s))):
            for b in block[1:]:
                for k in range(2):
                    rows.append([(int(i==block[0])-int(i==b))*r[k]
                                 for i in range(4) for r in rem])
    assert len(rows)==36 and mat(rows).rank()==36
    basis,dim = mat(rows).nullspace()
    assert dim==4
    # Canonicalize the basis so that the reported determinant scalar
    # does not depend on how nullspace orders or scales its generators.
    echelon,rank = basis.transpose().rref()
    assert rank==4
    basis = echelon.transpose()
    M = [[poly([int(basis[10*i+j,k]) for j in range(10)])
          for k in range(4)] for i in range(4)]
    C,r = divmod(det(M),D**3)
    assert not r and C.degree()==0
    # Cramer's rule computes the four entries of A u.
    u = [int(i in missing)-int(4 in missing) for i in range(4)]
    cubics = []
    for j in range(4):
        B = [row[:j]+[poly([u[i]])]+row[j+1:] for i,row in enumerate(M)]
        g,r = divmod(det(B),D**2)
        assert not r and g.degree()<=3
        cubics.append(g)
    W = mat([coeff(g,4) for g in cubics])
    assert W.rank()==3
    # If h annihilates W, the two adjacent windows of h annihilate R
    # because both R and xR are in W.
    h,dim = W.nullspace()
    assert dim==1
    S = mat([[int(h[i+j,0]) for j in range(3)] for i in (0,1)])
    z,dim = S.nullspace()
    assert dim==1 and z[2,0]
    R = poly([int(z[i,0]/z[2,0]) for i in range(3)])
    # Reduce A u modulo R. Both coefficient vectors lie on the answer line.
    T = mat([coeff(g%R,2) for g in cubics])
    assert T.rank()==1
    j = next(k for k in (0,1) if any(T[i,k] for i in range(4)))
    G = [sum(a*int(T[i,j]) for i,a in enumerate(row)) for row in M]
    return int(C[0]),R,G

for name,(root,rows) in cases.items():
    f = poly([-19,47,-41,21] if name=="A" else [-21,41,-47,19])
    assert not f(root) and f.derivative()(root)
    F = list(map(poly,rows))+[poly([])]
    splits = {s:gcd(F[i]-F[j] for i,j in combinations(range(5),2)
                    if (i in s)==(j in s))
              for k in (1,2) for s in combinations(range(5),k)}
    assert "".join(str(d.degree()) for d in splits.values())=="000002223221220"
    all_factors = prod(splits.values())
    assert all_factors.gcd(all_factors.derivative()).degree()==0
    seven = {s:d for s,d in splits.items() if d.degree()==2}
    assert len(seven)==7
    print("Case",name,"residue",root,"modulo",P)
    for missing,d in seven.items():
        six = {s:a for s,a in seven.items() if s!=missing}
        c,R,G = recover(six,missing)
        assert R==d and G[0][0] and F[0][0]
        assert all(g*int(F[0][0])==h*int(G[0][0]) for g,h in zip(G,F))
        edge = "".join(str(i+1) for i in missing)
        print(edge,"C",c,"recovered monic (constant, linear)",*coeff(R,2))
print("14/14: rank 36, nonzero determinant quotient, cubic rank 3, divisor and tuple recovered.")
