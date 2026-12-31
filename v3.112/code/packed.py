"""Second elimination on homogeneous slices using integer packing.
Adapted from GST v3.111 first.py. Shares only the polynomial definitions.
"""
import limit
from degree112 import R,a,b,f,i,h,j,n,o,r,p,l,s,forms,degrees,deg
from struct import pack,unpack
from itertools import combinations,combinations_with_replacement

def slice_forms(mu):
    # Use the h slot for h+n, retaining all eight homogeneous coordinates.
    equations=[]
    for g,d in zip(forms,degrees,strict=True):
        for var,expr in ((a,f-h-l-n+o),(b,f-s-i-j+n-o),
                         (f,-2*h+3*j+4*n+5*o-l+p+4*r+2*s),
                         (i,mu*h+5*j+2*n-3*o+5*l+2*p-r+3*s),(h,h-n)):
            g=g.compose(var,expr)
        assert deg(g)==d
        equations.append(g)
    return equations

def mons(d):
    for m in combinations_with_replacement(range(8),d):
        yield tuple(m.count(k) for k in range(8))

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
    idx={m:k for k,m in enumerate(mons(7))}
    slots=[R.gens.index(v) for v in (h,j,r,p,n,o,l,s)]
    rows={}
    count=0
    for g in forms:
        terms=[]
        for m,w in g.items():
            e=tuple(m[k] for k in slots)
            assert sum(e)==sum(m)==deg(g) and int(w)==w
            terms.append((e,int(w)%101))
        for u in mons(7-deg(g)):
            count+=1
            row=sum(w<<(32*idx[tuple(a+b for a,b in zip(u,e,strict=True))]) for e,w in terms)
            add(row,rows)
    free=[m for m,c in idx.items() if c not in rows]
    assert count==5218 and len(idx)==3432 and len(rows)==3208 and min(m[0] for m in free)==2
    assert (7,0,0,0,0,0,0,0) in free
    assert 100+2*len(idx)*100**2<2**32
    print('Matrix',count,'by',len(idx),'rank',len(rows),'modulo 101.')
    print('Free monomials',len(free),'maximum affine degree',max(7-m[0] for m in free))
    d=len(free)
    # A commutator slot starts with two dot products, the second
    # multiplied by 100. Elimination adds at most d pivot multiples.
    assert (1+100+1)*d*100**2 < 2**32
    B={idx[m]:1<<(32*k) for k,m in enumerate(free)}
    for col in sorted(rows):
        acc=sum((101-x)*B[j] for j,x in enumerate(digits(rows[col],col+1)[:-1]) if x)
        B[col]=packrow([x%101 for x in digits(acc,d)])
    def times(k,m):
        return idx[tuple(v-(j==0)+(j==k) for j,v in enumerate(m))]
    return [[B[times(k,m)] for m in free] for k in range(1,8)]

def action(row,V):
    return sum(c*v for c,v in zip(digits(row,len(V)),V,strict=True))

def verify(mu):
    print("Homogeneous section",mu,flush=True)
    matrices=reduce_basis(slice_forms(mu))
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
    assert dims==[131,214,222]
    print('Commutator rows and their first two extensions:',*dims)

if __name__=='__main__':
    for mu in (1,2):verify(mu)
