"""Integer column identities, ranks and direction minors. No determinant expansion needed."""
import limit
from sympy import Matrix, Rational as Q, symbols, expand, Poly
import matrix120 as m
r,u,v,x,y,p,q=symbols('r u v x y p q')
degrees=(2,2,1,1,1)
weights=(1,1,2,2,0)
rows=[[e.as_expr() for e in block] for block in (m.R,m.S,m.D,m.E,m.C)]
Bu=(1+u)*x+(1-3*u)*p
Bv=(1+v)*y+(1-3*v)*q

def construct(d):
    data=[]; names=[]; wt=[]
    for block,h,w,name in zip(rows,degrees,weights,'RSDEC'):
        line=[e.coeff(r,i) for i in range(h+1) for e in block]
        for k in range(d-h+1):
            data.append([0]*(3*k)+line+[0]*(3*(d-h-k)))
            names.append(name+str(k))
            wt.append(w-k)
    return Matrix(data),names,wt

def mod(a):return int(a.p)*pow(int(a.q),-1,101)%101
def determinant(M):return M.det(method='domain-ge')
def check():
    for row,h,w in zip(rows,degrees,weights):
        for e in row:
            assert all(sum(t[3:])==t[0]+w and t[0]<=h for t in Poly(e,r,u,v,x,y,p,q).monoms())
        for g,L,b in ((row[0],v*q,x),(row[1],u*p,y)):
            assert not expand(sum(g.coeff(r,i).subs(b,0)*L**(h-i) for i in range(h+1)))
    print('Both high-column identities hold in ZZ for every block.')
    T,n,w=construct(3)
    S,k,z=construct(2)
    assert T.shape==(13,12) and S.shape==(8,9)
    print('T3 order:',*n,'weights:',*w)
    assert sum(w)==5 and sum(z)==7
    for delete,index,sgn,ident in [('D0',1,-1,{'S0':(1+v)*Bv,'E0':p*(1+v)*Bv}),
                                    ('E0',0,1,{'R0':-(1+u)*Bu,'D0':-q*(1+u)*Bu})]:
        for j,name in enumerate(n):
            if name!=delete:assert not expand(T[j,index]+sgn*T[j,2]-ident.get(name,0))
        assert sum(w)-w[n.index(delete)]+3*sum(range(4))-3==18
    assert [sum(z)+3*sum(range(3))-i-2 for i in range(3)]==[14,13,12]
    print('Both low-column identities hold in ZZ. Reduced degrees: 18, 18 and 14, 13, 12.')
    tests=[(3,1,'122/5','537/10','-92/5','-123/10'),(3,1,1,2,'3/2',3)]
    output=[]
    for values in tests:
        sub=dict(zip((u,v,x,p,y,q),map(Q,values)))
        assert m.relation.as_expr().subs(sub)==0 and all(sub.values())
        M=T.xreplace(sub); N=S.xreplace(sub)
        raw=[]; red=[]
        for name,H in [('D0',Bv),('E0',Bu)]:
            val=determinant(M.extract([j for j in range(13) if n[j]!=name],range(12)))
            raw.append(mod(val))
            red.append(mod(val/(x*y*H).subs(sub)))
        cs=[mod((-1)**i*determinant(N.extract(range(8),[j for j in range(9) if j!=i]))/(x*y).subs(sub)) for i in (2,5,8)]
        print(values,'raw',raw,'reduced',red,'cofactors',cs)
        output.append((raw,red,cs))
    assert output[0]==([35,25],[45,18],[54,73,91])
    assert output[1]==([79,15],[61,16],[6,74,21])
    assert Matrix([a[1] for a in output]).det()%101==26
    print('Test determinant modulo 101: 26.')
if __name__=='__main__':check()
