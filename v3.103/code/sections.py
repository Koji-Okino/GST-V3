"""Properness of eight sections and point bounds for GST v3.103.

Linear algebra is over the prime field of order 101. A row is a packed
nonnegative integer, one 32-bit position for each monomial, most significant
positions used as pivots first. All pivot rows are reduced modulo 101.
When eliminating, the largest possible digit is 100+1287*100*100,
so addition and scalar multiplication never carry to a neighboring digit.
"""
from itertools import combinations_with_replacement
from struct import pack, unpack
from math import comb
from lifted import (R,I0,L0,h,j,i,l,n,o,r,p,f,a,b,Q,P,I,la,val,leading,
                    quads,cubics,x8,y8,deg)

def monomials(k,d):
    for e in combinations_with_replacement(range(k),d):
        yield tuple(e.count(v) for v in range(k))

def rank(forms,variables,d,prime=101):
    k=len(variables)
    idx={m:t for t,m in enumerate(monomials(k,d))}
    assert prime+len(idx)*prime**2 < 2**32
    slots=[R.gens.index(v) for v in variables]
    rows={}
    masks=[(1<<(32*i))-1 for i in range(len(idx))]
    for z in forms:
        terms=[]
        for e,v in z.items():
            m=tuple(e[i] for i in slots)
            assert sum(m)==sum(e)==deg(z) and int(v)==v
            terms.append((m,int(v)%prime))
        for mon in monomials(k,d-deg(z)):
            row=sum(c<<(32*idx[tuple(a+b for a,b in zip(m,mon))]) for m,c in terms)
            while row:
                lead=(row.bit_length()-1)//32
                coeff=(row>>(32*lead))%prime
                if not coeff:
                    row &= masks[lead]
                elif lead in rows:
                    row=(row+(prime-coeff)*rows[lead]) & masks[lead]
                else:
                    width=lead+1
                    pattern='<%dI'%width
                    vals=unpack(pattern,row.to_bytes(4*width,'little'))
                    inverse=pow(coeff,-1,prime)
                    norm=[(c*inverse)%prime for c in vals]
                    assert norm[-1]==1
                    rows[lead]=int.from_bytes(pack(pattern,*norm),'little')
                    break
    return len(rows),len(idx)

def main():
    u,e,v,w,k1,k2=quads
    alpha=u-w-I0
    beta=v-u-L0
    c=2*e+v+w-u
    assert all(z.diff(m)==0 for m in (I0,L0) for z in (alpha,beta,c))
    x1=r*r*Q-la*L0
    y1=2*(h-r)*L0-r*Q*l
    x2=p*p*P+la*val(I,1)
    y2=2*(j+2-p)*val(I,1)-p*P*(i+2)
    assert k1*L0-x1*l==r*y1 and k2*val(I,1)-x2*(i+2)==p*y2
    assert [x1,x2]==cubics[7:9]
    forms=[]
    for z in (k1,k2,c,e,x1,y1,x2,y2):
        z=z.compose(I0,-alpha).compose(L0,-beta)
        z=leading(z.compose(a,a+x8).compose(b,b+y8))
        z=z.compose(f,-j-n-o+p).compose(i,h-j-n+o+p).compose(l,-h-j-o-r)
        forms.append(z)
    assert list(map(deg,forms))==[2,2,2,3,3,3,3,3]
    rr,cols=rank(forms,[h,j,r,p,n,o],8)
    assert rr==cols==comb(13,5)==1287
    print('Two saturation identities verified. Section degrees:', *map(deg,forms))
    print('Degree-eight rank modulo 101:',rr,'of',cols)
    B=5**2*2**4*3**4
    assert [B*k//2 for k in (2,6,8,9,20)]==[32400,97200,129600,145800,324000]
    print('Base',B,'Taylor',3*B,'exceptional bases',4*B,'finite total',9*B//2)
    print('Finite ratios',4*B,'multiple-root locus',10*B)
if __name__=='__main__':
    main()
