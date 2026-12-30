"""Additional checks of the input rows and rank calculations of large189.
Reconstruct differential operators term by term on exponent tuples.
Share the coefficient extraction, then use reverse pivot selection and
fraction-free elimination on polynomial matrices in place of interpolation.
"""
from pathlib import Path
from runpy import run_path
from functools import reduce
from flint import fmpz_poly as Poly, nmod_mat
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
data=run_path(str(here/'large189.py'))
# The key (t,scalar,qs,parts) encodes T^t, a list of scalar indices, q^qs,
# and an unordered product of the centered power means.
def make(terms):
    out={}
    for t,s,u,b,n in terms:
        k=(t,tuple(sorted(s)),u,tuple(sorted(b)))
        out[k]=out.get(k,0)+n
    return {k:v for k,v in out.items() if v}


P=make([(4,(),0,(),1),(2,(1,),0,(2,),1),(1,(2,),0,(3,),1),
        (0,(3,),0,(4,),1),(0,(4,),0,(2,2),1)])


def action(src,j):
    for (t,s,u,b),n in src.items():
        # Differentiate the T power and integrate by parts.
        yield t+j,s,u,b,n*(t+j+1)
        yield t+j,s,u+1,b,n
        if t: yield t-1,s,u,b+(j+1,),-t*n
        if j==2: yield t,s,u+1,b+(2,),n
        for l,r in enumerate(b):
            d=b[:l]+b[l+1:]
            yield t,s,u,d+(r+j,),n*r
            if r>2: yield t,s,u,d+(r-1,j+1),-n*r


def second(src,m):
    for t,s,u,b,n in action(src,2):
        yield t,s,u+1,b,n
        yield t,s,u,b,m*n
    for t,s,u,b,n in action(make(action(src,1)),1):
        yield t,s,u,b,-n


def red(src):
    for (t,s,u,b),n in make(src).items():
        assert 0<=t<=4
        if t<4: yield t,s,u,b,n
        else:
            for (i,l,v,d),x in P.items():
                if i<4: yield i,s+l,u+v,b+d,-x*n


def first(f): return make(red(action(f,1)))
def other(f): return make(red(second(f,5)))
A=make(red(second(P,6)))
B=first(A)
C=first(B)
D=other(A)
count=0
for row,f in zip([A,B,C,D,first(C),other(B),first(D)],data['F'],strict=True):
    coeffs={(t,*(s.count(i) for i in range(1,5)),u,*(b.count(i) for i in range(2,10))):v
            for (t,s,u,b),v in row.items()}
    assert coeffs==dict(f.items())
    count+=len(coeffs)
print('Seven coefficient rows agree on',count,'nonzero terms.')


def bareiss(A):
    prev=Poly([1])
    for k in range(len(A)-1):
        if not A[k][k]:
            i=next(i for i in range(k+1,len(A)) if A[i][k])
            A[k],A[i]=A[i],A[k]
        pivot=A[k][k]
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                q,rem=divmod(A[i][j]*pivot-A[i][k]*A[k][j],prev)
                assert not rem
                A[i][j]=q
        prev=pivot
    return A[-1][-1]


def check(e,k):
    cols,rows=data['equations'](e,k)
    mat=[[v.get(c,Poly([])) for c in cols] for _,v in sorted(rows.items(),reverse=True)]
    if (e,k)==(6,0):
        drop=cols.index((0,0,2,0))
        mat=[r[:drop]+r[drop+1:] for r in mat]
    # New rows may introduce accidental roots. Test the gcd of several minors.
    common=Poly([])
    for h in (97,83,211):
        p=998244353
        reduced,rk=nmod_mat([[int(z(h))%p for z in r] for r in mat],p).transpose().rref()
        assert rk==len(mat[0])
        sub=[mat[next(j for j in range(len(mat)) if reduced[i,j])][:] for i in range(rk)]
        # Take out numerical contents and polynomial common factors, retaining the factors.
        product=Poly([1])
        for _ in range(2):
            for i,row in enumerate(sub):
                g=reduce(lambda x,y:x.gcd(y),row)
                sub[i]=[u//g for u in row]
                product*=g
            sub=[list(r) for r in zip(*sub)]
        det=bareiss(sub)*product
        assert det
        common=common.gcd(det)
        if all(q<8 for q,j in common.roots()): break
        mat=mat[1:]+mat[:1]
    print('cutoff',e,'stage',k+1,'rank',rk,'gcd degree',common.degree(),
          'integer roots >=8',sorted(int(q) for q,j in common.roots() if q>=8),flush=True)
    assert all(q<8 for q,j in common.roots())


for k in range(6): check(6 if k else 7,k)
check(6,0)
