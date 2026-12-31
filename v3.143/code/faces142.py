import limit
from hashlib import sha256
from flint import fq_default_ctx, fq_default_poly_ctx, fmpz_mod_poly_ctx
from pathlib import Path
import json
from flint import nmod_mat,nmod_poly
from math import comb
P=998244353
table=Path(__file__).resolve().parents[1]/'data'/'F139.json'
assert sha256(table.read_bytes()).hexdigest()=='1b17019c017c7e4a640ac3af0653867e949243ba864f24d885b9d576454bb41c'
f=nmod_mat(json.loads(table.read_bytes()),P)
j=pow(3,(P-1)//4,P)
S=[0,None,'g','h',pow(2,-1,P),P-1,j,P-j,1,pow(3,-1,P),P-2]
def cmatrix(s,d):
 if s is None:
  return nmod_mat([[int(k+l==d) for k in range(d+1)] for l in range(95)],P),nmod_mat(95,d+1,P)
 if s in ('g','h'):
  even=[1,0]; odd=[0,1]
  for k in range(d-1):
   even.append((even[-1]+even[-2])%P)
   odd.append((odd[-1]+odd[-2])%P)
  if s=='h':
   even=[(x+y)%P for x,y in zip(even,odd)];odd=[-x for x in odd]
 else:
  even=[pow(s,k,P) for k in range(d+1)];odd=[0]*(d+1)
 def part(z):return nmod_mat([[(comb(k,l)*z[k-l])%P if k>=l else 0 for k in range(d+1)] for l in range(95)],P)
 return part(even),part(odd)
def charts():
 left=[tuple(x*f for x in cmatrix(a,322)) for a in S]
 right=[tuple(x.transpose() for x in cmatrix(a,326)) for a in S]
 charts={}
 for i,(a,b) in enumerate(left):
  for l,(c,d) in enumerate(right):
   h=b*d
   charts[i,l]=a*c+h,a*d+b*c+h
 return charts
def val(f):
 a,b=f
 return next(d for d in range(95) if any(a[d-i,i] or b[d-i,i] for i in range(d+1)))

NAMES=['0','inf','g','h','1/2','-1','i','-i','1','1/3','-2']
SIZE=95
Z=nmod_poly([0,1],P)


def sheared(f,s):
    # Substitute the previous second coordinate by w+s*x.
    g=nmod_mat(SIZE,SIZE,P)
    for d in range(SIZE):
        coeff=nmod_poly([int(f[d-i,i]) for i in range(d+1)],P)(Z+s)
        for i in range(d+1):
            g[d-i,i]=coeff[i]
    return g


def edge(f,A,B,m):
    # Use powers indexed by the actual w exponent, including gaps.
    assert m//min(A,B)<SIZE
    for i in range(m//A+1):
        for j in range((m-A*i-1)//B+1):
            assert not f[i,j]
    pts=[((m-j*B)//A,j) for j in range(m//B+1)
         if (m-j*B)%A==0 and f[(m-j*B)//A,j]]
    assert pts
    off=pts[0][1]
    poly=nmod_poly([0]*(pts[-1][1]-off+1),P)
    for i,j in pts:
        poly[j-off]=int(f[i,j])
    return set(pts),poly


def chain(f,weights,full=True,skip=False):
    # The first normal is (1,1) for the sector B>=A.
    old=None
    for index,(A,B,m) in enumerate(weights):
        pts,poly=edge(f,A,B,m)
        if old is None:
            if full:
                assert any(i==0 for i,j in pts)
            else:
                assert A==B==1
        else:
            assert prev_A*B>prev_B*A and len(pts&old)==1
        if index or not skip:
            assert poly.gcd(poly.derivative())==1
        old,prev_A,prev_B=pts,A,B
    assert any(j==0 for i,j in pts)


def ordinary(f,m,slope=None):
    h=nmod_poly([int(f[m-i,i]) for i in range(m+1)],P)
    assert h.degree()>=m-1
    g=h.gcd(h.derivative())
    assert g==(1 if slope is None else Z-slope)


def main():
    data=charts()
    keep=[]
    for i in range(11):
        for j in range(i,11):
            a,b=val(data[i,j]),val(data[j,i])
            if min(a,b)>=2:
                print(NAMES[i],NAMES[j],a,b)
                keep.append((i,j))
    assert keep==[(0,0),(0,1),(0,10),(1,1),(1,4),(1,5),(1,8),(1,9),(2,2),(3,3),(4,6),(4,7),(8,8)]
    print('Unordered residue pairs:',len(keep))
    chain(data[1,1][0],[(1,1,47),(1,2,60),(2,5,124),(1,4,65),(1,5,66)],False)
    chain(data[8,8][0],[(1,1,12),(1,2,13)],False)
    chain(data[8,1][0],[(2,1,72),(4,3,198),(1,1,61),(3,4,190),(1,2,66)])
    chain(data[5,1][0],[(4,1,69),(3,1,67),(2,1,64),(1,1,48),(1,2,54),(1,3,56)])
    assert all(3*i+j>=67 for i in range(23) for j in range(67)
               if 4*i+j>=69 and 2*i+j>=64)
    chain(data[0,1][0],[(2,1,6),(1,1,5),(1,2,7),(1,8,13)])
    print('Five charts at infinity or (1,1) verified.')

    f=data[0,0][0]
    pts,h=edge(f,1,1,63)
    assert h.gcd(h.derivative())==(Z-1)**42*(Z+1)**3
    chain(f,[(1,1,63),(1,2,66)],False,True)
    chain(sheared(f,P-1),[(1,1,63),(1,2,67)],False,True)
    chain(sheared(f,1),[(1,1,63),(10,13,759),(3,4,231),(2,3,163),
                       (3,5,254),(4,7,343),(1,2,88),(2,5,181),
                       (1,3,92),(1,4,93)],False,True)
    print('Origin: slopes +1 and -1 and all three sectors verified.')

    ordinary(data[0,10][0],2)
    ordinary(data[1,4][0],2)
    ordinary(data[1,9][0],3)
    for j in (6,7):
        slope=2*S[j]%P
        f=data[4,j][0]
        ordinary(f,4,slope)
        chain(sheared(f,slope),[(1,1,4),(1,2,6)],False,True)
    field=fq_default_ctx(modulus=fmpz_mod_poly_ctx(P)([-1,-1,1]))
    polys=fq_default_poly_ctx(field)
    for k in (2,3):
        a,b=data[k,k]
        h=polys([field([int(a[8-i,i]),int(b[8-i,i])]) for i in range(9)])
        assert h.degree()==8 and h.gcd(h.derivative()).degree()==0
    print('Three rational centers and both pairs of quadratic conjugates verified.')


if __name__=='__main__':
    main()
