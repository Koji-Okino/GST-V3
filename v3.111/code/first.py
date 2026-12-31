"""Residual cubic and finite projection. Matrix routines adapted from GST v3.110 special.py."""
import limit
from itertools import combinations, combinations_with_replacement
from struct import pack, unpack
from lifted import (R, t, a, b, h, j, i, l, n, o, f, r, p, P, Q, I, la,
                    I0, L0, val, H, B, F, G, L, coeff, quads, cubics, x8, y8, deg)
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
    S = cubics[4]
    z = symbols('z')
    def hom(g):
        return sum(w*z**(deg(g)-sum(m)) *
                   prod(v.as_expr()**q for v,q in zip(R.gens,m,strict=True) if q)
                   for m,w in g.items())
    Z = coeff(H*I - B*F*G - L*((h+i-f+b)*t),2)
    T = la*I0-r*Z
    assert [deg(g) for g in (Z,T,S)] == [2,3,3]
    assert S == r*Q*I0-L0*Z
    assert r*S-L0*T == I0*x1
    assert l*T-r*(2*(h-r)*I0-l*Z) == -k1*I0
    # Homogeneous identities on the graph, including both boundary charts.
    rx, px, ix, lx = (v.as_expr() for v in (r,p,i,l))
    assert expand(hom(T)-hom(la)*z*I0.as_expr()+rx*hom(Z))==0
    assert expand(rx*hom(S)-L0.as_expr()*hom(T)-I0.as_expr()*hom(x1))==0
    assert expand(hom(k2)*hom(val(I,1))*z-hom(x2)*(ix+2*z)-px*hom(y2))==0
    assert expand(lx*hom(T)-rx*(2*(h.as_expr()-rx)*z*I0.as_expr()-lx*hom(Z))
                  +hom(k1)*z*I0.as_expr())==0
    pt = dict.fromkeys([v.as_expr() for v in R.gens],0)
    pt.update({z:1,h.as_expr():2,rx:1,px:1,lx:2,ix:-4,b.as_expr():-1,L0.as_expr():1})
    assert [hom(g).xreplace(pt) for g in (k1,k2,x1,x2,la,S,T)] == [0,0,0,0,1,4,4]
    print('Graph identities and test point verified. D5 = T = 4.')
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
    assert list(map(deg,forms))==[2]*3+[3]*5+[5]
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
    assert count==5166 and len(idx)==3003 and len(rows)==2911 and min(m[0] for m in free)==4
    assert (8,0,0,0,0,0,0) in free
    assert 100+2*len(idx)*100**2<2**32
    print('Matrix',count,'by',len(idx),'rank',len(rows),'modulo 101.')
    print('Free monomials',len(free),'maximum affine degree',max(8-m[0] for m in free))
    d=len(free)
    # A commutator slot starts with two dot products, the second
    # multiplied by 100. Elimination adds at most d pivot multiples.
    assert (1+100+1)*d*100**2 < 2**32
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
    for _ in range(3):
        before=list(rows.values())
        for v in before:
            for V in matrices:
                add(action(v,V),rows)
        dims.append(len(rows))
    assert dims==[40,72,88,92]
    print('Commutator rows and their first three extensions:',*dims)
    B=(2*24+5)*2**4*3**3
    assert (B,7*B//2,3*B,9*B//2,10*B,3*B+1)==(22896,80136,68688,103032,228960,68689)
    print('B',B,'tangent',7*B//2,'level one',3*B,'finite',9*B//2,'double',10*B)
if __name__=='__main__':
    verify()
