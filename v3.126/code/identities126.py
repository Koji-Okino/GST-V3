"""Check intermediate identities (5)-(8), (30)-(31), (36) and (40)-(42)."""
import limit
import sympy as sp
from poles126 import ROOT, PROOFS, check
import json
import cubics122 as raw

def sums():
    words=json.loads((ROOT/'data'/'remaining124.json').read_text())
    A,B,F,G,H,I,J,K,L,M,N,O=sp.symbols("A B F G H I J K L M N O")
    u,v,w,t=sp.symbols("r11 r13 r59 r75")
    for idx,pol in PROOFS:
        table,gaps=check(idx,pol,*words[idx][1:],details=True)
        def val(c):return sum(k*sp.Symbol(j) for j,k in c.items())
        def interval(*marks):
            assert all(pair in gaps for pair in zip(marks,marks[1:]))
        offsets=[val(c) for c in table.values()]
        rows=[j-offsets[0] for j in offsets[1:]]
        if pol=='I':
            if idx==0:
                interval("r11","B")
                interval("B","r13","G")
            else:
                interval("G","r11","B")
                interval("r13","G")
            interval("B","r59","M")
            interval("A","r75","K")
            assert offsets[0]==A+B+F+G+J+O and val(table[11])==A+J+K+2*N+O+u
            tests=[2*F-(2*N+M-w+t+v),J-(A+M+K-B+v-G),
                   2*L-(2*B+2*G+2*N-M+t-v-w), L-(2*B+2*G-K+t-u-w),
                   O-(A+B+M-u+v-w),2*O-(2*A-2*G+2*K+2*N+M-w+v-t),
                   2*H-(4*A-2*B-2*G+2*K-2*N+3*M-t+3*v-w),
                   3*M+A-2*H-((t-A)+3*(G-v)+(w-B)+2*(N-A)+2*(B-K)+(B-G)),
                   2*L-2*B-2*N-((G-v)+(G-M)+(t-A)+(A-w))]
        elif pol=='L':
            interval("K","r84","A")
            tests=[H-(B+M+G-K+sp.Symbol('r84')-A)]
        elif pol=='N':
            interval("B","r59","M")
            tests=[H-I-(A+B+M-2*O-w)]
        elif pol=='O':
            interval("M","r65","A")
            tests=[J-L-(A+B+M-2*N-sp.Symbol('r65'))]
        syms=sorted(set().union(*(e.free_symbols for e in rows+tests)),key=str)
        mat=sp.linear_eq_to_matrix(rows,syms)[0].T
        for expr in tests:
            rhs=sp.linear_eq_to_matrix([expr],syms)[0].T
            sol=next(iter(sp.linsolve((mat,rhs))))
            assert all(c.is_Integer for c in sol)
            assert sp.expand(expr-sum(c*q for c,q in zip(sol,rows)))==0
    print('Verified the stated residual gaps and every intermediate sum identity in (5)-(8).')

def axes():
    z,s,w,D=sp.symbols('z s w D')
    a,b=2*z-1,1+z*z
    x,p,y,q=w+a*s,1+b*s,w-a*s,1-b*s
    K=b*x-a*p
    assert sp.expand(K-(b*w-a))==0
    assert sp.expand(b*(x-y)-a*(p-q))==0
    actual=[K,(x-p)*(y-q),p*q,x*y,(z*x-p)*(z*y-q)]
    expected=[b*w-a,(w-1)**2-(a-b)**2*D,1-b**2*D,w**2-a**2*D,(z*w-1)**2-(z*a-b)**2*D]
    for X,Y in zip(actual,expected):
        assert sp.expand(X-Y.subs(D,s*s))==0
    print('Verified the equal-parameter chart and all five nonzero products.')

def constant():
    u,v,t,z=sp.symbols('u v t z')
    r=raw.r
    y=t*z/2
    sub={raw.x:1,raw.p:t,raw.y:y,raw.q:z}
    a,b,c,d,h=[sp.expand(f.xreplace(sub)) for f in (raw.a,raw.b,raw.c,raw.d,raw.h)]
    A=(u**2-1)*t**2+2*u*(1-u)*t-1
    B=(v**2-1)*z**2+2*v*(1-v)*z*y-y**2
    E=A+B+2*((u**2+v**2)*y-(u+v)*t*z+t*y+z)
    k=u**2*y/v**2
    assert sp.expand(a-A-r*v**2*y)==sp.expand(b-B-r*u**2*y**2)==0
    assert sp.expand(h.coeff(r,1)-E)==0
    assert sp.expand(c-(1-r*v**2*y))==sp.expand(d+b+y**2*(1-u**2*r))==0
    assert sp.cancel(sp.expand(b-k*a).coeff(r,1))==0
    assert sp.cancel(sp.expand(d+b-k*c-2*b).coeff(r,1))==0
    assert sp.cancel((v**2*y+u**2*(2*A+1))*y-v**2*(y**2+k+2*k*A))==0
    assert sp.cancel((u**2*y+v**2*(2*B+y**2))-v**2*(y**2+k+2*B))==0
    print('Derived both slopes, both constants and h1 from the quotients, and checked the two constant equations.')

if __name__=='__main__':
    sums()
    axes()
    constant()
