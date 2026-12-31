"""Check the two-pole product and sum arguments with exact arithmetic."""
import limit
from fractions import Fraction as Q
from itertools import product
from math import gcd
import sympy as sp

WORDS=('AGNkIbM','AGNkbMi','AlGkNbM')
INCREASING=('BMAGNK','AGNKBM','GKNBMA')
INDEX=(0,1,22)
ROWS={'I':[0,3,11,13,55,59,75,80], 'L':[0,3,11,12,61,65,75,84],
      'N':[0,2,12,13,59,61]}
BLOCK=dict(zip('ABFGHIJKLMNO','1 2 12 13 14 15 23 24 25 34 35 45'.split()))
QUADS='FHIJLNO'
V=[v for v in product(range(-2,3),repeat=5)
   if sum(v)==0 and gcd(*v)==1 and v>tuple(-a for a in v)]
assert len(V)==165

def b(j,X):
    return sum(V[j][int(i)-1] for i in BLOCK[X])

def invisible(j):
    return ''.join(X for X in BLOCK if not b(j,X))

def ratios(pole,point,table):
    for j,(inv,value) in table.items():
        assert invisible(j)==inv and Q(b(j,point),b(j,pole))==value

def chart(order,prime):
    word=WORDS[order]
    poles='LN' if order==2 else 'IN'
    pole=poles[prime]
    cut=word.upper().index(pole)
    marks=word[cut+1:]+word[:cut].swapcase()
    if not prime:
        assert marks.upper()==INCREASING[order]
    x={X:sp.Symbol(X) for X in BLOCK}
    x[poles[1-prime]]=0
    S=sp.Symbol('S')
    z=sp.symbols('z:100')
    equations=[]
    intervals={}
    for j in sorted(set(ROWS[pole]+([17,64,76] if order<2 else []))):
        inv=invisible(j)
        e=9-sum(1+(X in QUADS) for X in inv)
        assert e>=0 and b(j,pole)
        first=b(j,pole)*(-1)**word[cut].islower()
        seq=[(pole,first)]
        sign=1
        for letter in marks:
            X=letter.upper()
            if X in inv:
                sign*=(-1)**(1+(X in QUADS))
            else:
                seq.append((X,sign*b(j,X)*(-1)**letter.islower()))
        seq.append((pole,first*(-1)**e))
        changes=[X+Y for (X,a),(Y,c) in zip(seq,seq[1:]) if a*c<0]
        if j in ROWS[pole]:
            assert len(changes)==e
        else:
            assert e==2 and not changes
        intervals[j]=changes
        equations.append(sum(x[X] for X in inv)+(z[j] if e else 0)-S)

    # The identities below must belong to the rational row span of the
    # common-sum equations before imposing any inequalities.
    A,B,G,K,M=[x[i] for i in 'ABGKM']
    checks=[]
    if order<2:
        if not prime:
            assert intervals[13]==['BG' if not order else 'IG']
            assert set(intervals[55])=={'BM','AK'} and intervals[75]==['AK']
            assert 'NK' in marks.upper() and not intervals[17]
            a,g,k,b0,w=-A,-G,K,M-B,G-z[13]
            checks=[z[17]-(k+g-w),z[64]-(w-2*b0),z[76]-2*(b0-a-w),
                    z[55]-B-A-(2*b0+2*k-(a-g)-2*w-(z[75]-A))]
        else:
            checks=[z[17]+2*G,z[64]+z[76]-(2*A-G-K)]
    else:
        if not prime:
            assert intervals[11]==['GB'] and intervals[65]==['MA']
            assert intervals[84]==['KA'] and intervals[61]==['NB','MA']
            a,b0,c,k=A-K,B-K,M-K,-K
            h=x['H']
            p,s=z[84]-K,z[65]-K
            checks=[p-a+G-K+B+M-h,z[75]-K-p-(a+b0+c-2*k)+s,
                    x['I']+h-K-z[11],3*h+2*A+2*B+G-2*K-2*z[11]-z[61]-z[65]]
        else:
            assert intervals[13]==['BG'] and intervals[59]==['BM']
            assert intervals[61]==['NB','MA']
            checks=[2*x['H']-K-M-z[13]+z[59]-z[61],x['H']+x['I']-M-z[13]]
    variables=sorted(set.union(*(p.free_symbols for p in equations+checks)),key=str)
    def rank(expressions):
        M,v=sp.linear_eq_to_matrix(expressions,variables)
        return M.row_join(v).rank()
    assert rank(equations)==rank(equations+checks)

def products():
    ratios('I','N',{0:('ABFGJO',1),17:('AGHLM',1),64:('FHJM',1),76:('BGKLO',-1)})
    ratios('L','K',{0:('ABFGJO',-1),65:('FIJN',Q(1,2)),75:('BGHNO',-1),84:('BHIMN',1)})
    x={X:sp.Symbol(X) for X in BLOCK}
    A,B,G,K,M=[x[i] for i in 'ABGKM']
    x["N"]=0
    def val(j,point):
        return sp.prod((point-x[i])**(2 if i=='N' else 1) if i in 'ABGKMN'
                       else x[i] for i in invisible(j))
    r=val(0,0)*val(17,0)/(val(64,0)*val(76,0))
    assert sp.cancel(r-A**2*G/K)==0
    # The signs of the coordinates are fixed by each order.
    for order in (0,1):
        subs=dict(zip((A,B,G,K,M),marks(order,(1,)*5)))
        for j in (17,64,76):
            R=val(0,0)*sp.Rational(b(j,'N'),b(j,'I'))/val(j,0)
            assert R.subs(subs).subs({x[i]:1 for i in QUADS})>0
    r=val(0,K)*val(84,K)/(val(65,K)*val(75,K))
    assert sp.cancel(r-(K-A)*(K-B)*(K-M)/K**2)==0
    assert invisible(11)=='AJKNO' and invisible(13)=='AJLMO'
    assert b(11,'L') and not b(13,'L') and b(13,'N')
    assert all(i-j==-2*k for i,j,k in zip(V[11],V[13],V[0]))
    a,b0,c,k=sp.symbols('a b c k')
    W=a+b0+c-2*k
    assert sp.expand(a*(a+W-a)-c*(a+W-c)-(a-c)*(a+b0-2*k))==0
    t,y=sp.symbols('t y')
    U=t*t*(t-K)*(t-y)/(t-M)
    assert sp.cancel(U.subs(t,B)+B**2*(B-K)*(B-y)/(M-B))==0
    assert sp.cancel(U.subs(t,G)+G**2*(K-G)*(y-G)/(M-G))==0
    D,E=sp.symbols('D E')
    e=(D-E)/(B*E-G*D)
    assert sp.cancel(D*(1+G*e)-E*(1+B*e))==0

def marks(order,d):
    assert len(d)==5 and min(d)>0
    seq=INCREASING[order]
    x=dict(zip(seq,[Q(sum(d[:j])) for j in range(6)]))
    return [x[i]-x['N'] for i in 'ABGKM']
def inv(x): return [-1/v for v in x]
def old(order,d):
    tests=([(2,0,-1,0,2)],[(0,-1,1,2,1),(-2,-2,2,2,3),(-1,0,2,0,2)],[(-2,3,8,3,2),(4,2,-2,0,3),(4,-1,1,0,2)])[order]
    ok=all(sum(i*j for i,j in zip(c,d))>0 for c in tests)
    A,B,G,K,M=marks(order,d)
    a,b,g,k,m=inv([A,B,G,K,M])
    if order==2:
        q=g+k+m+a
        return ok,max(B-G+2*K,q)>0,max(G-K+B+M,q)>0
    P=A-G+2*K+M-B
    U=2*a+b-k-g-(0 if order else b)
    w=max(0,2*G-3*A+3*B-2*K-3*M)*max(0,k+m+g)
    return ok,max(P,U)>0,19-w>0 and (19-w)**2>192
def test(order,d,verbose=False):
    A,B,G,K,M=marks(order,d)
    if order<2:
        a,g,k,b=-A,-G,K,M-B
        R=2/a-1/g+1/k
        l=g*(k-g)/(2*k-g) if k>g else Q(0)
        m=min(k+g,b+k-(a-g)/2)
        if not order:m=min(m,G-B)
        f=lambda w:16*k*(2*b-w)*(a+w-b)-a*a*g*g*max(R,0)**2*(k+g-w)
        if verbose:
            assert (l,m,f(l),f(m))==(0,Q(3,2),24,18)
            print('IN',l,m,f(l),f(m))
        return l<m,min(f(l),f(m))<0
    a,b,c,k=A-K,B-K,M-K,-K
    W=a+b+c-2*k
    C=a*b*c
    if a*a*b<=2*k*k*(2*a+b-2*k):return False,None
    l=2*k*k*min(c*(W-c),a*(W-a))/(C-2*k*k*c)-a+G-K+B+M
    y0=max(G,(3*l+B+G-2*K)/2)
    if y0>=B:return True,False
    if C<=2*k*k*a:return True,True
    m=k*k*W*W/(2*(C-2*k*k*a))-a+G-K+B+M
    def e(y):
        D=B*B*(B-K)*(B-y)/(M-B)
        E=G*G*(K-G)*(y-G)/(M-G)
        return (D-E)/(B*E-G*D)
    if m>0 or e(y0)>1/M:return True,True
    Y=max(y0,l-K)
    if Y>=B:return True,False
    if verbose:
        assert (l,m,y0,e(y0),Y,e(Y),1/K+1/M+1/A)==(Q(-2,3),Q(-15,32),Q(-1,2),Q(1,5),Q(1,3),Q(-1,5),Q(-1,6))
        assert e(y0)-1/M==Q(-3,10)
        print('LN',l,m,y0,e(y0),Y,e(Y),1/K+1/M+1/A)
    return True,e(Y)>1/K+1/M+1/A

if __name__=='__main__':
    products()
    for i in range(3):
        for prime in (0,1):
            chart(i,prime)
    print('Six charts, residual intervals, sum identities and product cancellations verified.')
    for i in range(3):
        for d,expected in [((1,1,1,1,1),(True,False)),((1,1,1,1,2),(True,True))]:
            assert all(old(i,d)) and test(i,d,d[-1]==1)==expected
        print('Order',INDEX[i],'equal gaps excluded. Gaps (1,1,1,1,2) pass.')
    assert all(old(2,(3,3,1,2,1))) and test(2,(3,3,1,2,1))==(False,None)
    assert all(old(2,(2,1,1,1,1))) and test(2,(2,1,1,1,1))==(True,False)
    print('Two further LN witnesses checked against both earlier lists.')
