"""Determinant and reconstruction on synthetic interpolation data over Q."""
import limit
from pathlib import Path
from itertools import combinations
from math import prod
import sys
from sympy import Matrix, Poly, QQ, symbols, resultant, cancel
t=symbols('t')
def pol(x):
    return Poly(x,t,domain=QQ)
def at(x,p):
    return pol(x).eval(p)
def crt(seq):
    return prod(resultant(q,p,t) for p,q in combinations(seq,2))

def test(case):
    F,I,L=t**2+1,t**2+2,t**2+3
    G,K=t,t-1
    J,O=t**2+4,t**2+6
    N=t**2+2*t+5
    H=t**2+t+8
    a,b=2,3
    if case=='double':
        I=(t+1)**2
    if case=='two':
        N=t**2+5
    D=pol(N-O).nth(1)
    if case in ('line','two','zero'):
        r,d=(5,1) if case=='line' else (1,0)
        def target(p):
            return cancel(at(G*J*N,p)*(r+d*(p-2*D))/((r+d*p)*at(K*O,p)))-p*p
        H=t*t+target(a)*(b-t)/(b-a)+target(b)*(t-a)/(b-a)
    lam=pol(H-J).nth(1)-1+D
    S,P,Q=F*I*L,H*K*O,G*J*N
    U=P-Q
    V=t*U+2*D*Q
    AB=(t-a)*(t-b)
    assert pol(U).degree()<=4 and pol(V-lam*AB*t**3).degree()<=4
    first=[F,H,I,K,L,O]
    second=[G,J,N]
    assert lam!=0 and crt(first+second+[t-a,t-b])!=0
    z0=t**9+3*t**8-t+1
    z1=z0+lam*AB*S
    rows=[]
    for factors,Z in [(first,z0),(second,z1)]:
        cols=[-Z*t**j/2 for j in range(4)]+[t**j for j in range(13)]
        for f in factors:
            divisor=pol(f)
            rem=[pol(v).rem(divisor) for v in cols]
            rows.extend([[v.nth(i) for v in rem] for i in range(divisor.degree())])
    rows.append([0,0,0,-1]+[0]*12+[1])
    phi=Matrix(rows)
    E=Matrix([[at(U,p),at(V,p)] for p in (a,b)])
    assert phi.shape==(17,17)
    # Verify every column of (14), including singular cases, directly from Phi.
    # Set T = T_low + SP(r_0 + r_1 t) and recover alpha from T.
    def coeffs(x,n):
        p=pol(x)
        assert p.degree()<n
        return [p.nth(i) for i in range(n)]
    inputs=[(0,t**i) for i in range(11)]+[(t**i,0) for i in range(4)]+[(0,S*P),(0,t*S*P)]
    change=Matrix([coeffs(c,4)+coeffs((T+c*z0)/2,13) for c,T in inputs]).T
    assert 2**13*change.det(method='domain-ge')==1
    mt=2*phi*change
    assert mt[:11,:11].det(method='domain-ge')==crt(first)
    assert mt[:11,11:]==Matrix.zeros(11,6)
    assert mt[-1,11:]==Matrix([[0,0,0,-1,0,1]])
    mt[:,14]+=mt[:,16]  # set r_1=d and expand at the bottom right
    mult=Matrix([[e for f in second for e in coeffs(
        pol(S*t**i).rem(pol(f)).as_expr(),pol(f).degree())] for i in range(5)]).T
    assert mult.det(method='domain-ge')==crt(second)*resultant(Q,S,t)
    five=mult.inv()*mt[11:16,11:16]
    cols14=[-lam*AB,-lam*t*AB,-lam*t**2*AB,V-lam*t**3*AB,U]
    assert five==Matrix([coeffs(c,5) for c in cols14]).T
    basis=Matrix([coeffs(c,5) for c in (AB,t*AB,t**2*AB,1,t)]).T
    assert basis.det()==1
    minor=(basis.inv()*five)[3:,3:]
    assert Matrix([[1,a],[1,b]])*minor==E[:,::-1]
    assert (b-a)*minor.det()==-E.det()
    actual=phi.det(method='domain-ge')
    expected=cancel(lam**3*crt(first)*crt(second)*resultant(Q,S,t)*E.det()/(16*(b-a)))
    assert expected==actual, (actual,expected)
    assert phi.to_DM().rank()==15+E.rank()
    assert E.rank()==dict(generic=2,double=2,line=1,zero=1,two=0)[case]
    for r,d in E.nullspace():
        beta=pol(r*U+d*V).exquo(pol(lam*AB))
        assert beta.nth(3)==d
        alpha=pol((beta.as_expr()*z0+S*P*(r+d*t))/2)
        assert alpha.degree()<=12 and alpha.nth(12)==d
        v=Matrix([beta.nth(k) for k in range(4)]+[alpha.nth(k) for k in range(13)])
        assert phi*v==Matrix.zeros(17,1)
    return [case,phi.to_DM().rank(),E.rank(),actual,expected,E.det(),len(E.nullspace())]

def main():
    rows=[test(case) for case in ('generic','double','line','zero','two')]
    table=[['system','rank17','rank2','det17','formula','det2','nullity']]+rows
    raw=''.join('\t'.join(map(str,row))+'\n' for row in table).encode('ascii')
    path=Path(__file__).resolve().parents[1]/'results'/'compression.tsv'
    if len(sys.argv)==3 and sys.argv[1]=='--export':
        with (Path(sys.argv[2])/'compression.tsv').open('xb') as fp:
            fp.write(raw)
    else:
        assert len(sys.argv)==1 and path.read_bytes()==raw
    print('Ordered 17 by 17 determinant agrees with the signed formula in all 5 tests.')
    print('Five intermediate columns in (14), both remainder maps and the final minor verified in all 5 tests.')
    print('Ranks:', [(r[1],r[2]) for r in rows])
    print('All 4 compressed kernel basis vectors lift exactly. Synthetic data only.')

if __name__=='__main__':
    main()
