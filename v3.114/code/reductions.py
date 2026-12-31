"""Exact coefficient equations, elimination and polynomial certificates."""
import limit
import json
from pathlib import Path
from sympy import symbols, Poly, diff, expand, groebner, QQ
from verify import verify
ROOT=Path(__file__).resolve().parents[1]
t,a,f,h,i,j,l,n,o,z,s,u,v,k,m,q,p,w,r,g,d,e=symbols('t a f h i j l n o z s u v k m q p w r g d e')
TARGET={38:l+1,43:o,52:n,47:n,40:(i+1)**2}
COUNTS={38:(11,4),43:(9,4),52:(11,3),47:(11,6),40:(13,15)}

def system(typ):
    F,H,I,J,L,N,O,Z,S=[1+x*t for x in (f,h,i,j,l,n,o,z,s)]
    A=B=Q=W=V=1
    P=v
    T=2+k*t+m*t*t
    order=[m,k,z,s,v,u,h,i,j,l,f,g,d,e,q,p,w,r,n,o]
    if typ==43:F,W,V=1,1+w*t,1+r*t
    if typ==52:H,J,I,L,W,V=H+d*t*t,J+e*t*t,1,1,1+w*t,1+r*t
    if typ==47:
        F,H,J,Q,P,T=F+g*t*t,H+d*t*t,J+e*t*t,1+q*t,v+p*t,2
        order=[z,s,v,u,h,i,j,g,d,e,q,p,f,l,n,o]
    if typ==40:
        A,L,P,V,Z=1+a*t,L+g*t*t,v+p*t,1+r*t,1
        order=[k,m,s,v,p,r,n,l,g,u,j,a,i,h,f,o]
    polynomials=[H*(1-t)*N-u*t*J*O-I*L,
                 H*I+u*t*B*F-(1-t)*N*Q,
                 J*L+(t-1)*A*F-t*O*P,
                 H*I-u*t*B*F-L*Z,
                 J*L-(t-1)*A*F-2*I*S,
                 F*T-A*I*O-B*L*N,
                 J*T-A*B*(1-t)*N-L*O*W,
                 H*T+u*A*B*t*O-2*I*N*V]
    eq=[c for poly in polynomials for c in Poly(poly,t).all_coeffs() if c!=0]
    eq.append(diff(2*H-L-Q,t).subs(t,0))
    seq=[x for x in order if any(y.has(x) for y in eq)]
    assert set(seq)==set().union(*(e0.free_symbols for e0 in eq))
    return eq,seq

def eliminate(eq,seq):
    while True:
        pivot=next(((x,b) for x in seq for b in eq if b.has(x) and diff(b,x).is_Rational),None)
        if pivot is None:return eq,seq
        x,b=pivot
        assert diff(b,x)!=0
        val=expand(x-b/diff(b,x))
        print(' ',x,'=',val)
        seq.remove(x)
        eq=[y for z0 in eq if (y:=expand(z0.subs(x,val)))!=0]

def check(bases=True):
    data=json.loads((ROOT/'data/identities.json').read_text('ascii'))
    assert [row['type'] for row in data]==list(TARGET)
    total=0
    for row in data:
        typ=row['type']
        eq,seq=system(typ)
        print('Case',typ,'inputs',len(eq),'priority',*seq)
        eq,seq=eliminate(eq,seq)
        print('Residuals:',len(eq),'variables',*seq)
        for pos,y in enumerate(eq):print(' ',pos,y)
        goal=TARGET[typ]
        assert len(eq)==COUNTS[typ][0]
        count,degree,largest=verify(row,eq,seq,goal)
        print('Exact identity:',row['denominator'],'times',goal,'terms',count,'degree',degree,'max',largest)
        total+=count
        if bases:
            gb=groebner(eq,*seq,order='grevlex',domain=QQ)
            rem=gb.reduce(expand(goal))[1]
            print('Basis elements',len(gb),'remainder',rem)
            assert len(gb)==COUNTS[typ][1] and rem==0
    assert total==274
    print('All 5 identities verified;',total,'integer coefficients.')

if __name__=='__main__':
    import sys
    assert sys.argv[1:] in ([],['--identities-only'])
    check(len(sys.argv)==1)
