"""Use full polynomials in T to construct the scalar template.

The comparison with the main code is made after the separate construction.
The coefficients of the two expansions are compared over Z.
"""
from itertools import combinations, permutations
from math import prod
from functools import cache
from flint import fmpz_mpoly_ctx

def generate(path):
    C = fmpz_mpoly_ctx.get(["T", *"abcdq", *["y"+str(i) for i in range(2,10)]])
    T,a,b,c,d,q,*means = C.gens()
    y = [1,0,*means]
    W = T**4+a*y[2]*T**2+b*y[3]*T+c*y[4]+d*y[2]**2

    def D(f,s):
        # Differentiate the whole product in T, including the vector field.
        assert max(f.degrees()[-s:]) <= 0
        ans = ((T**(s+1)-y[s+1])*f).derivative(0)
        ans += q*sum(y[i]*T**(s-i) for i in range(s+1))*f
        for j in range(2,10-s):
            ans += j*(y[j+s]-y[j-1]*y[s+1])*f.derivative(4+j)
        return ans

    def shift(f):
        return divmod(D(f,1),W)[1]

    def step(f,n=5):
        return divmod((q+n)*D(f,2)-D(D(f,1),1),W)[1]

    U = step(W,6)
    V = shift(U)
    Z = step(U)
    parts = [U,V,shift(V),Z,shift(shift(V)),step(V),shift(Z)]
    assert all(f.degrees()[0] <= 3 for f in parts)
    C0 = fmpz_mpoly_ctx.get([*"abcdq", *["y"+str(i) for i in range(2,10)]])
    rows = [[C0.from_dict({k[1:]:v for k,v in f.terms() if k[0]==j})
             for j in range(4)] for f in parts]

    @cache
    def minor(ids):
        if not ids:
            return C0.constant(1)
        j = 4-len(ids)
        return sum((-1)**l*rows[h][j]*minor(ids[:l]+ids[l+1:])
                   for l,h in enumerate(ids))

    weights = []
    for f in parts:
        w, = {k[0]+sum(j*u for j,u in enumerate(k[6:],2)) for k in f.monoms()}
        weights.append(w)
    assert weights == [6,7,8,8,9,9,9]
    indices = [I for I in combinations(range(7),4) if sum(weights[h] for h in I)<=30]
    assert len(indices)==7
    import minors190 as base
    assert list(base.sets)==indices and rows==base.rows
    count = sum(len(f) for row in rows for f in row)
    assert count==3122
    support=set()
    total=0
    with open(path,'w',encoding='ascii') as out:
        for I in indices:
            f = minor(I)
            expansion = base.zero
            for p in permutations(range(4)):
                sign = (-1)**sum(p[j]>p[k] for j,k in combinations(range(4),2))
                expansion += sign*prod(base.rows[h][j] for h,j in zip(I,p,strict=True))
            assert f == expansion
            total += len(f)
            for key,value in f.terms():
                support.add(key[:4])
                print(*key,int(value)%65537,file=out)
            print(-1,file=out)
    assert total==1028970 and len(support)==336 and (0,0,0,0) in support
    print('Exact match over Z:', count, 'row terms,',total,'determinant terms,',len(support),'scalar columns')
