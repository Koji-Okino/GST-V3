"""Exact arithmetic in a chart where all ten sextics retain degree six."""
from base71 import (E, K, V, x, pol, vec, coprime, solve_constants, blocks,
                    recover, prod, Matrix)

def residues(b,c):
    for k,A,B,C in blocks(b,c):
        for e in {3: [(1,2),(3,4),(3,5)], 4: [(4,5)], 5: []}[k]:
            L=b[e]
            yield L,(-A*B.invert(L)).rem(L)

def hankel(L,R):
    # s_j is the leading remainder coefficient of x^j R divided by lc(L).
    T=R.rem(L)
    s=[]
    for j in range(5):
        s.append(T.nth(5)/L.LC())
        T=(T*pol(x)).rem(L)
    return Matrix(3,3,lambda i,j:s[i+j])

def candidate(L,R):
    H=hankel(L,R)
    if H.rank()!=2: return None
    i,j=H.T.rref()[1]
    w=H.row(i).cross(H.row(j))
    u=pol(sum(w[t]*x**t for t in range(3)))
    v=(u*R).rem(L)
    if v.degree()>2: raise ArithmeticError("Hankel recovery")
    if v.is_zero or max(u.degree(),v.degree())<2 or u.gcd(v).degree()!=0:
        return None
    return u,v

def combine(data):
    D,R=pol(1),pol(0)
    for L,T in data:
        R=R+D*((T-R)*D.invert(L)).rem(L)
        D=D*L
    return D,R

def least_degree(D,R):
    rows=[(pol(1),R),(pol(0),D)]
    def degree(row): return max(a.degree() for a in row)
    while True:
        rows.sort(key=degree)
        a,b=rows
        m,n=map(degree,rows)
        v,w=[[p.nth(d) for p in row] for row,d in zip(rows,(m,n))]
        if v[0]*w[1]!=v[1]*w[0]: return m
        i=0 if v[0] else 1
        f=pol((w[i]/v[i])*x**(n-m))
        rows[1]=tuple(q-f*p for p,q in zip(a,b))

def complete(data,choice=0):
    if set(data)!=set(E): raise ValueError("Use all ten keys i < j")
    b={k:pol(v) for k,v in data.items()}
    if any(p.degree()!=6 for p in b.values()) or not coprime(b.values()):
        raise ValueError("Need pairwise coprime sextics in a chart preserving degree")
    c=solve_constants(b)
    if c is None: return "constants",None
    tests=list(residues(b,c))
    pair=candidate(*tests[choice])
    if pair is None: return "local",None
    u,v=pair
    if any(not (v-R*u).rem(L).is_zero for L,R in tests):
        return "agreement",None
    a=recover(b,c,vec(u,3).col_join(vec(v,3)))
    if (any(p.is_zero or p.degree()>2 for p in a.values()) or
        sum(1 for p in a.values() if p.degree()<2)>1 or
        not coprime(list(a.values())+list(b.values()))):
        return "factors",None
    d={}
    for i,j in E:
        rest=set(V)-{i,j}
        d[i,j]=c[i,j]*b[i,j]*prod(a[k] for k in rest)*prod(b[e] for e in E if set(e)<=rest)
    f={1:pol(0),**{j:d[1,j] for j in range(2,6)}}
    if any(f[j]-f[i]!=d[i,j] for i,j in E): raise ArithmeticError("additivity")
    return "completion",(a,c,f)
