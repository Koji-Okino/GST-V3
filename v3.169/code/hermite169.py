"""Complementary jets and the fourteen exact characteristic-zero eliminations."""
import limit
import sympy as sp
import flint as f
from functools import lru_cache

def jets():
    h=sp.symbols("a b c d")
    z=sp.Symbol("z")
    X=[v*z for v in h]+[1]
    def Q(i,j):
        return sp.expand(sum((X[k]-X[l])**2 *
          (-2 if i not in (k,l) and j not in (k,l) else 1)
          for k in range(5) for l in range(k))/6)
    assert not sp.expand(Q(0,1)+Q(2,3)+Q(0,4)).as_poly(z).rem(sp.Poly(z**2,z)).as_expr()
    assert Q(0,4).coeff(z,1)==-sum(h)/3
    linear=[sp.expand(Q(0,j).coeff(z,1)-sum(h)/6) for j in (1,2,3)]
    M=sp.Matrix(linear).jacobian(h)
    assert M.rank()==3 and M*sp.ones(4,1)==sp.zeros(3,1)
    print('Complementary jets, local rank and kernel OK')

ctx=f.fmpz_mpoly_ctx.get(('a','b','x','y','t'))
a,b,x,y,t=ctx.gens()
O=ctx.constant(1);Z=ctx.constant(0)
def det(mat):
    d={0:O}
    for row in mat:
        nex={}
        for m,w in d.items():
            for k,p in enumerate(row):
                if (m>>k)&1 or not p:continue
                j=m|(1<<k)
                nex[j]=nex.get(j,Z)+((-1)**((m>>(k+1)).bit_count()))*w*p
        d=nex
    return d[(1<<len(mat))-1]
def evalt(p,v):
    return p.compose(a,b,x,y,v)
def run(lam,mode):
    r=lam*a*b
    num=(t-1)*(t-r)
    den=lam*(t-a)*(t-b)
    forms={'A':(num-den)//t,'B':num+den,'C':num*lam-den,'D':num*lam+den}
    signs={1:((Z,1),(None,-1)),2:((x,1),),3:((y,1 if mode[1] in 'AB' else -1),),4:((O,1),(a,-1)),5:((r,1),(b,-1))}
    @lru_cache(None)
    def pair(i,j):
        w=5
        pp=[q for k in [i,j] for q in signs[k]]
        out=[q for k in signs if k not in [i,j] for q in signs[k]]
        row1=[];row2=[]
        for sign in [1,-1]:
            vv=[z for z,s in pp if s==sign]
            p=O
            for z in vv:
                if z is not None:p*=(t-z)**2
            for d in range(w+1-2*len(vv)):
                row1.append(t**d*p if sign==1 else Z)
                row2.append(t**d*p if sign==-1 else Z)
        def at(p,v):
            if v is not None:return evalt(p,v)
            return ctx.from_dict({k[:4]+(0,):z for k,z in p.to_dict().items() if k[4]==w})
        M=[[(1 if s==1 else 9)*at(p,v)-at(q,v) for p,q in zip(row1,row2)] for v,s in out]
        return M,row1,row2,out
    def cond(i,j):
        M,_,_,_=pair(i,j)
        return det(M)
    def der(i,j,k):
        M,P,Q,out=pair(i,j)
        v,s=signs[k][0]; digit=1 if s==1 else 9
        if 1 in [i,j]:
            # remove equation at k
            M=[m for m,(z,_) in zip(M,out) if z!=v]
        D=det(M+[[evalt(digit*p.derivative(4)-q.derivative(4),v) for p,q in zip(P,Q)]])
        B=det(M+[[evalt(q,v) for q in Q]])
        return D,B
    def extra():
        L,H=der(1,4,3)
        R,S=der(2,5,3)
        return L*S+R*H
    def norm(g):
        if mode=="BB" and not g%(x-y): g=g//(x-y)
        if mode=='BB':
            u=forms['B'];coef=(u-(1+lam)*t*t-2*r)//t
            g=g.resultant((1+lam)*(y+x)+coef,3)
            g=g.resultant(evalt(u,x),2)
        else:
            for z,key,ind in [(x,mode[0],2),(y,mode[1],3)]:
                g=g.resultant(evalt(forms[key],z),ind)
        return g
    def clean(q):
        for J in [a,b,a-1,b-1,lam*a-1,lam*b-1,a-b,r-1]:
            while q and not q%J:q=q//J
        return q.primitive()[1]
    def res(F,G):
        u,v=F.degrees()[1],G.degrees()[1]
        bound=F.degrees()[0]*v+G.degrees()[0]*u
        def group(P):
            D=[f.fmpz_poly() for j in range(P.degrees()[1]+1)]
            for (i,j,k,m,n),co in P.to_dict().items():
                D[j][i]=co
            return D
        A,B=group(F),group(G)
        points=[];vals=[]
        for z in range(2,2*bound+10):
            k=(z//2)*(1-2*(z%2))
            L,R=[f.fmpz_poly([c(k) for c in D])for D in (A,B)]
            if L.degree()!=u or R.degree()!=v:continue
            points.append(k);vals.append(L.resultant(R))
            if len(vals)>bound:break
        assert len(vals)==bound+1
        Y=f.fmpz_poly([vals[0]])
        M=f.fmpz_poly([1]);X=f.fmpz_poly([0,1])
        for i,k in enumerate(points[1:]):
            M=M*(X-points[i])
            h,rem=divmod(vals[i+1]-Y(k),M(k))
            assert not rem
            Y+=M*h
        return Y
    F,G,H=[clean(norm(g)) for g in [cond(1,4),cond(1,5),extra()]]
    # Evaluate the b-resultants at good integers, then use Newton interpolation.
    U,V=res(F,G),res(F,H)
    W=U.gcd(V)
    assert U and V and W
    X=f.fmpz_poly([0,1])
    orders=[]
    for factor in (X,X-1,lam*X-1):
        j=0
        while not W%factor:
            W=W//factor
            j+=1
        orders.append(j)
    assert W.degree()==0
    result=(U.degree(),V.degree(),*orders)
    print(mode,lam,*result,flush=True)
    return result

if __name__=='__main__':
    jets()
    print("mode lambda degU degV i j k")
    expected={
      "AB": ((266,516,14,12,12),(210,436,14,1,1)),
      "BA": ((266,565,14,10,12),(210,467,14,1,1)),
      "BB": ((224,496,16,16,16),(128,324,16,0,0)),
      "AC": ((104,186,8,0,0),(104,186,8,0,0)),
      "AD": ((290,544,18,8,8),(238,464,14,2,2)),
      "BC": ((290,594,18,8,8),(238,496,14,2,2)),
      "BD": ((876,1694,36,52,52),(480,1158,48,4,4))}
    for mode,answers in expected.items():
        for lam,correct in zip((3,-3),answers):
            assert run(lam,mode)==correct
    print("All fourteen primitive gcds verified over Q.")
