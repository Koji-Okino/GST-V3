"""The cases 112212122 and 112222112. Recompute the graph, count multiplicities, reduce three ideals."""
import limit
from itertools import product
from contacts import system, dirs, planes, res, dot, dotrow
from local import check2, inds, span
from sympy import symbols, expand, diff, Poly, groebner, QQ

def counts(word):
    s=system(word)
    ln=word=='112222112'
    R,peak,_=dirs(s)
    L,_=check2(s,R,False)
    P,_=check2(s,L,True)
    assert (len(R),len(L),len(P))==((275,140,124) if ln else (245,141,132))
    print(word,'graph stages',len(R),len(L),len(P))
    vectors=list(P.values())
    def value(j,row):return dot(vectors[j],dotrow(row))
    equal={j for j in range(len(P)) if len({value(j,row) for row in s['top']})==1}
    active={j for j in range(len(P)) if value(j,s['u']('G1','L'))}
    pool={j for i in active for j in inds(s['adj'][i])}
    assert len(equal)==(123 if ln else 131) and len(active)==19 and pool<=equal
    assert all(value(j,s['la'])==0 and all(value(j,x)==0 for x in s['x'].values()) for j in pool)
    labels=s['labels']
    assert labels=='ABFHIJLNOQZPSWV'
    tracked={y for y in labels if ('G1',y) in s['key']}
    assert tracked==set(labels)-{'P'}
    masks={frozenset(y for y in tracked if value(j,s['u']('G1',y))) for j in equal}
    rows=[[labels.index(y) for y in p+r if y in labels] for p,r in zip(planes,res)]
    ranges=[range(int(y=='L'),s['cap'][y]+1) for y in labels]
    ntest=nrank=nkeep=nq=0
    for v in product(*ranges):
        ntest+=1
        a=[int('G' in p)+sum(v[t] for t in row) for p,row in zip(planes,rows)]
        if any(span(sum(1<<j for j,h in enumerate(a) if h>q))>>i&1 for i,q in enumerate(a)):
            continue
        nrank+=1
        U={y for y,t in zip(labels,v) if t and y in tracked}
        if set().union(*(m for m in masks if m<=U))!=U:
            continue
        nkeep+=1
        assert set('AHILN')<=U
        if 'Q' in U:
            nq+=1
            assert set('FJ')<=U
            if 'S' not in U:
                assert ln and v[labels.index('H')]==v[labels.index('I')]==2 and 'O' in U
    assert (ntest,nrank,nkeep,nq)==((124416,79,31,31) if ln else (124416,82,26,22))
    assert len(pool)==(29 if ln else 31)
    print('GL columns',len(active),'neighbour union',len(pool),'equal orders',len(equal))
    print('Multiplicity tuples: total, span, support, Q at zero',ntest,nrank,nkeep,nq)

def ideals(exceptional=False):
    t,b,f,h,i,j,l,n,o,p,c,u=symbols('t b f h i j l n o p c u')
    D=n-o
    lam=h-j-1+D
    A=G=t
    B=t-b
    F,H,I,J,L,N=(t*(t+x) for x in (f,h,i,j,l,n))
    O=t**2+o*t+c
    K=t-1
    Q=2*t+h+i+f-b+2-2*n
    P=2*t+j+l+f-1-2*o
    S=(j+l-f+1)*t+(j*l+f if exceptional else 0)
    Z=(h+i-f+b)*t
    W=-t+i+2*b+1-2*D
    V=t-l-2*D
    T=A*I*O-B*L*N
    polynomials=[H*K*N-G*J*O-lam*I*L,J*L+A*F*K-G*O*P,H*I+B*F*G-K*N*Q,
        J*L-A*F*K-I*S,H*I-B*F*G-L*Z,J*T-A*B*F*K*N-L*O*F*W,H*T+A*B*F*G*O-I*N*F*V]
    coeffs=[z for x in polynomials for z in Poly(expand(x),t).all_coeffs() if z!=0]
    extra=[2*p*(j+2-p)+lam*(i+2),p*(1+l)-1-o-c,p*P.subs(t,1)-1-j,
           p*(1+i)-(b-1)*(1+n),(1-b)**2*(1+l)-V.subs(t,1)*(1+i)**2,
           2*(1+i)*(1+j)-(1+l)*(1+f)*W.subs(t,1)]
    for condition,expected in ([(c,4)] if exceptional else [(P.subs(t,0),7),(c,34)]):
        eq=coeffs+extra+([h,i] if exceptional else [])+([Q.subs(t,0),condition] if condition!=c else [condition,Q.subs(t,0)])+[u*lam-1]
        seq=[u,b,f,h,j,n,o,p,c,i,l]
        eliminated=[]
        while True:
            for x in seq:
                for z in eq:
                    z=expand(z)
                    if z.has(x) and diff(z,x).is_number and diff(z,x)!=0:
                        y=expand(x-z/diff(z,x))
                        eq=[expand(g.subs(x,y)) for g in eq]
                        eliminated.append(x)
                        seq.remove(x)
                        break
                else:continue
                break
            else:break
        expected_order = {7:[b,f,j,o],34:[b,o,c],4:[b,h,o,c,i,j,p]}
        assert eliminated==expected_order[expected]
        assert (exceptional or i in seq) and n in seq and l in seq
        eq=[Poly(g,*seq).clear_denoms()[1].as_expr() for g in eq if g!=0]
        basis=groebner(eq,*seq,domain=QQ,order='grevlex')
        rem=[basis.reduce(expand((1+l)*(x-l)))[1] for x in ([n] if exceptional else [i,n])]
        assert len(basis)==expected and not any(rem)
        print('Case',condition,'= 0; variables',seq,'equations',len(eq),'basis',len(basis),'remainders',rem)

if __name__=='__main__':
    counts('112212122')
    counts('112222112')
    ideals()
    ideals(True)
