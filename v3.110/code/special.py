"""Special first cubic. Only lifted.py and limit.py are needed from earlier releases."""
import limit
from itertools import combinations, combinations_with_replacement
from struct import pack, unpack
from lifted import (R, t, a, b, h, j, i, l, n, o, f, r, p, P, Q, I, la,
                    I0, L0, val, quads, cubics, x8, y8, deg)
from sympy import symbols, expand
from math import prod

def equations():
    u,e,v,w,k1,k2 = quads
    x1,x2 = cubics[7:9]
    y1 = 2*(h-r)*L0-r*Q*l
    y2 = 2*(j+2-p)*val(I,1)-p*P*(i+2)
    assert k1*L0-x1*l == r*y1 and k2*val(I,1)-x2*(i+2) == p*y2
    alpha,beta,c = u-w-I0,v-u-L0,2*e+v+w-u
    assert all(g.diff(q)==0 for g in (alpha,beta,c) for q in (I0,L0))
    S = cubics[0]-cubics[3]
    z = symbols('z')
    def hom(g):
        return sum(w*z**(deg(g)-sum(m)) *
                   prod(v.as_expr()**q for v,q in zip(R.gens,m,strict=True) if q)
                   for m,w in g.items())
    T = hom(S)
    p0,i0,j0 = (v.as_expr() for v in (p,i,j))
    cut = {p0:0,i0:0,z:0}
    assert expand(T.xreplace(cut))==0
    # Partial derivatives on z=i=p=0, before any elimination.
    assert expand((T.diff(p0) - hom(P)*(L0.as_expr()-l.as_expr())).xreplace(cut))==0
    assert expand((T.diff(i0) - 2*j0*l.as_expr()+o.as_expr()*hom(P)).xreplace(cut))==0
    delta = (hom(la)*T.diff(p0)-2*j0*T.diff(i0)).xreplace(cut)
    assert expand(delta.diff(L0.as_expr())-(hom(la)*hom(P)).xreplace(cut))==0
    pt = dict.fromkeys([v.as_expr() for v in R.gens],0)
    pt.update({z:1,h.as_expr():2,r.as_expr():1,p0:1,l.as_expr():2,i0:-4})
    assert [hom(g).xreplace(pt) for g in (k1,k2,x1,x2,S)] == [0,0,0,0,-54]
    print('Graph equations, special cubic, two boundary restrictions and nonzero test verified.')
    forms=[]
    for g in (k1,k2,c,e,x1,y1,x2,y2,S):
        g=g.compose(I0,-alpha).compose(L0,-beta)
        source_degree=deg(g)
        for var,expr in ((a,a+x8),(b,b+y8),(f,1-j-n-o+p),
                         (i,2+h-j-n+o+p),(l,3-h-j-o-r)):
            g=g.compose(var,expr)
        # t no longer occurs. Use its position to store the homogenizing exponent.
        assert g.diff(t)==0 and deg(g)==source_degree
        forms.append(R.from_dict({(deg(g)-sum(m),*m[1:]):w for m,w in g.items()}))
    assert list(map(deg,forms))==[2]*3+[3]*5+[4]
    return forms

def mons(d):
    for m in combinations_with_replacement(range(7),d):
        yield tuple(m.count(k) for k in range(7))

def packrow(values):
    return int.from_bytes(pack('<%dI'%len(values),*values),'little')

def digits(row,width):
    return unpack('<%dI'%width,row.to_bytes(4*width,'little'))

def add(row,rows):
    # Each signed subtraction is addition of a nonnegative residue times
    # a normalized pivot. One 32-bit slot per entry, no carries.
    while row:
        c = (row.bit_length()-1)//32
        digit = (row>>(32*c))%101
        if digit and c not in rows:
            inv=pow(digit,-1,101)
            rows[c]=packrow([(x*inv)%101 for x in digits(row,c+1)])
            return
        if digit:
            row+=(101-digit)*rows[c]
        row &= (1<<(32*c))-1

def reduce_basis(forms):
    idx={m:k for k,m in enumerate(mons(8))}
    slots=[R.gens.index(v) for v in (t,h,j,r,p,n,o)]
    rows={}
    count=0
    for g in forms:
        terms=[]
        for m,w in g.items():
            e=tuple(m[k] for k in slots)
            assert sum(e)==sum(m)==deg(g) and int(w)==w
            terms.append((e,int(w)%101))
        for u in mons(8-deg(g)):
            count+=1
            row=sum(w<<(32*idx[tuple(a+b for a,b in zip(u,e,strict=True))]) for e,w in terms)
            add(row,rows)
    free=[m for m,c in idx.items() if c not in rows]
    assert count==5292 and len(idx)==3003 and len(rows)==2951 and min(m[0] for m in free)==5
    assert (8,0,0,0,0,0,0) in free
    assert 100+2*len(idx)*100**2<2**32
    print('Matrix',count,'by',len(idx),'rank',len(rows),'modulo 101.')
    print('Free monomials',len(free),'maximum affine degree',max(8-m[0] for m in free))
    d=len(free)
    B={idx[m]:1<<(32*k) for k,m in enumerate(free)}
    for col in sorted(rows):
        s=sum((101-x)*B[j] for j,x in enumerate(digits(rows[col],col+1)[:-1]) if x)
        B[col]=packrow([x%101 for x in digits(s,d)])
    def times(k,m):
        return idx[tuple(v-(j==0)+(j==k) for j,v in enumerate(m))]
    return [[B[times(k,m)] for m in free] for k in range(1,7)]

def action(row,V):
    return sum(c*v for c,v in zip(digits(row,len(V)),V,strict=True))

def verify():
    matrices=reduce_basis(equations())
    rows={}
    for U,V in combinations(matrices,2):
        for u,v in zip(U,V,strict=True):
            add(action(u,V)+100*action(v,U),rows)
    dims=[len(rows)]
    for _ in range(2):
        before=list(rows.values())
        for v in before:
            for V in matrices:
                add(action(v,V),rows)
        dims.append(len(rows))
    assert dims==[32,48,52]
    print('Commutator rows and their first two extensions:',*dims)
    B=(24*3-2-2)*2**4*3**3
    assert (B,7*B//2,3*B,9*B//2,10*B,3*B+1)==(29376,102816,88128,132192,293760,88129)
    print('B',B,'tangent',7*B//2,'level one',3*B,'finite',9*B//2,'double',10*B)
if __name__=='__main__':
    verify()
