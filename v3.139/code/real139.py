"""Top coefficients, signs and product reconstruction in the chart AGkbM."""
import limit
from fractions import Fraction
from itertools import product
from math import gcd, prod
from flint import fmpz_mpoly_ctx

names = 'abmdFHIJLNOfhijlnoX'
R = fmpz_mpoly_ctx.get(tuple(names))
a,b,m,d,F,H,I,J,L,N,O,f,h,i,j,l,n,o,X = R.gens()
# Capital letters denote root sums. Lower-case f,h,... denote products.
quad = 'FHIJLNO'
Q = {t:X*X-s*X+p for t,s,p in zip(quad,(F,H,I,J,L,N,O),(f,h,i,j,l,n,o),strict=True)}
Q.update(A=X-a,B=X-b,K=X,M=X-m,G=R.constant(1))
def D(word):
    return prod(Q[t] for t in word)
blocks = dict(zip('ABFGHIJKLMNO','1 2 12 13 14 15 23 24 25 34 35 45'.split(),strict=True))
rows = [v for v in product(range(-2,3),repeat=5)
        if not sum(v) and gcd(*v)==1 and next(t for t in v if t)>0]
assert len(rows)==165
def invisible(v):
    return ''.join(t for t,s in blocks.items() if sum(v[int(k)-1] for k in s)==0)
def cf(w,k):
    return R.from_dict({key[:-1]+(0,):c for key,c in w.to_dict().items() if key[-1]==k})
def residual_sign(v,word,at):
    # Order after G is k,b,M,a. C_9 was divided out.
    pos='KBMA'.index(at)
    parity=sum(t in word for t in 'KBMA'[pos+1:])
    z=sum(v[int(k)-1] for k in blocks[at])*(1,1,-1,1)[pos]*(-1)**parity
    assert z
    return 1 if z>0 else -1

P4=d*D('ABFJO')
P3=D('ABFHKN')
P2=P3-D('AHIJO')
P1=P4+D('BHJLN')
def P(v):
    return sum(c*w for c,w in zip(v[:4],(P1,P2,P3,P4),strict=True))
for k,w in [(0,'ABFGJO'),(2,'ABFILM'),(3,'ABFHKN'),(12,'AHIJO'),(80,'BHJLN')]:
    assert invisible(rows[k])==w
d0=-H+I+L+m-N
assert cf(P3-P4-D('ABFILM'),9)==0
assert cf(P3-P4-D('ABFILM'),8)==d0-d
assert cf(P3-P4-D('ABFILM'),0)==a*b*f*(m*i*l-d*j*o)
assert cf(P2-P4,0)==a*j*o*(h*i-b*d*f)
assert cf(P1,0)==a*b*d*f*j*o-b*h*j*l*n
assert cf(P4,0)==a*b*d*f*j*o
zero=R.constant(0)
for k,word,c,root,marks,signs,target in [
        (11,'AJKNO',-1,2*H-L-m,'B',[-1],zero),
        (13,'AJLMO',-1,2*I-N,'B',[1],a*m*j*l*o),
        (59,'FHLO',1,I+2*J-2*F,'BM',[-1,1],-f*h*l*o),
        (65,'FIJN',2,a+b-2*F+3*H-2*I-m+O,'MA',[-1,1],-f*i*j*n),
        (84,'BHIMN',2,a+F-2*I+J+L-2*m,'KA',[-1,1],-b*m*h*i*n)]:
    # root is multiplied by |c|.
    v=rows[k]
    assert invisible(v)==word
    assert c==v[0]+v[2]
    rhs=D(word)*(c*X-(1 if c>0 else -1)*root)
    diff=P(v)-rhs
    assert cf(diff,9)==0 and cf(diff,8).compose(a,b,m,d0,*R.gens()[4:])==0
    assert cf(rhs,0)==target*root
    assert [residual_sign(v,word,q) for q in marks]==signs
    assert (v[1]+v[3])=={11:0,13:2,59:-2,65:-1,84:-1}[k]
print('Five degree-zero and five degree-one contrasts verified.')
print('Leading coefficients, signs and evaluations at K agree.')

# Verify the monomial solution over positive reals by additive exponents.
# U,R,S,T denote mu,rho,sigma,tau. First seven columns are the unknowns.
symbols='fhijlnoabmdURST2'
def row(eq):
    num,den=eq.split('=')
    return [Fraction(num.count(t)-den.count(t)) for t in symbols]
def reduce_system(eqs):
    M=list(map(row,eqs))
    for j in range(7):
        k=next(k for k in range(j,7) if M[k][j])
        M[k],M[j]=M[j],M[k]
        t=M[j][j]
        M[j]=[z/t for z in M[j]]
        for k in range(7):
            if k!=j:
                t=M[k][j]
                M[k]=[u-t*v for u,v in zip(M[k],M[j],strict=True)]
    return M
given=['mil=djo','hi=bdf','adfo=hln','Uml=2bdf',
       'Rhl=2abdj','2Sin=abdo','2mThin=adfjo']
solved=['ffRS=abmmUT','hhb=mUSf','ih=bdf','lmU=2bdf',
        'jh=mmUT','oURS=2abbbd','nbl=aio']
assert reduce_system(given)==reduce_system(solved)
# c=jl/o, and c^4=kappa^4 sigma.
check=row('jjjjllllaaabbbbb=oooommmmUUURRRTTTTTS')
for k,line in enumerate(reduce_system(given)):
    check=[x-check[k]*y for x,y in zip(check,line,strict=True)]
assert not any(check)
print('The seven products and the fourth power of c follow by exact exponents.')

# A further identity from M. The four gaps g,q,x,y and z stand for
# m-b, a-m, m-lambda, m-rho and sigma-m, respectively.
assert invisible(rows[75])=='BGHNO'
alpha=a+F-J-L
assert P(rows[75])==D('BHN')*(D('JL')-X*(X-a)*Q['F'])
assert cf(D('JL')-X*(X-a)*Q['F'],3)==alpha
assert cf(D('JL')-X*(X-a)*Q['F'],4)==0
assert cf(D('JL')-X*(X-a)*Q['F'],0)==j*l
assert [residual_sign(rows[75],'BGHNO',k) for k in 'KMA']==[1,1,1]
assert [sum(rows[k][2:4]) for k in (11,59,65,75)]==[-2,-1,1,-2]
symbols='fhijlnoagmqdxyzC2'
rels=['mhn=djo','gdf=ih','qdfo=hln','mnx=2dgf','qgmh=2ijz','qgmn=loy','oC=2mqf']
out=row('2ddggggzCCC=mmmmmqqqqxxxy')
assert [sum(v*t for v,t in zip(col,(1,1,-1,-3,-1,1,3),strict=True))
        for col in zip(*map(row,rels),strict=True)]==out
print('The cubic identity at M follows from the seven evaluation equations.')
