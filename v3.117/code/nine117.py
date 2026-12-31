"""Check the 76 empty-flag assignments with nine poles, over Q."""
import limit
import csv
from collections import Counter
from pathlib import Path

import sympy as s

t = s.Symbol('t')
a,b,f,h,i,j,l,n,o,F,H,I,J,L,N,O,u,q,d,e,z,r,w,v,m,k = X = s.symbols(
    'a b f h i j l n o F2 H2 I2 J2 L2 N2 O2 u q d e z s w v m k')
A,B = 1+a*t,1+b*t
quadratic = [1+x*t+y*t**2 for x,y in zip(X[2:9],X[9:16])]
FF,HH,II,JJ,LL,NN,OO = quadratic
Q,P,Z,S,W,V,T = 1+q*t,d+e*t,1+z*t,1+r*t,1+w*t,1+v*t,1+m*t+k*t**2
rows = [
    (1-t)*HH*NN-u*t*JJ*OO-II*LL,
    HH*II+u*B*t*FF-(1-t)*NN*Q,
    JJ*LL-A*FF*(1-t)-t*OO*P,
    HH*II-u*t*B*FF-LL*Z,
    JJ*LL+A*FF*(1-t)-2*II*S,
    2*FF*T-A*II*OO-B*LL*NN,
    2*JJ*T-A*B*(1-t)*NN-LL*OO*W,
    2*HH*T+u*A*B*t*OO-2*II*NN*V]
R = [s.Poly(row,t) for row in rows]
eq = [p for row in R for p in row.all_coeffs() if p!=0]
eq += [2*h-l-q, (2*(j+2*J)*(1+i+I)-(i+2*I)*(1+j+J))*(d+e)
                   -e*(1+i+I)*(1+j+J)]
assert len(eq)==38

def check_index(path):
    with path.open(encoding='ascii',newline='') as stream:
        cases = [row for row in csv.DictReader(stream,delimiter='\t')
                 if row['flag']=='-' and set('ABFHIJLNO') <= set(row['M'])]
    counts = Counter()
    for row in cases:
        assert row['G'] in ('-','P') and row['K'] in ('-','Q')
        M = row['M']
        if 'W' in M and 'V' in M:
            counts['WV'] += 1
        elif 'F2' in M and 'H2' not in M:
            counts['F2'] += 1
        else:
            assert row['class_id']=='1' and M=='ABF2H2I2J2L2N2O2QP'
            counts['base'] += 1
    assert counts == {'WV':70,'F2':5,'base':1}
    assert {int(x['class_id']) for x in cases} == (
        set(range(1,20)) | set(range(34,51)) | set(range(65,74)))
    print('Index verified. 76 assignments in 45 reflection classes. Groups 70, 5, 1.')

def residue():
    # All substitutions below are triangular, with unit diagonal up to signs and twos.
    sub = dict.fromkeys((a,b,F,H,I,J,L,N,O),s.S.Zero)
    work = [p.xreplace(sub) for p in eq]
    for y in [u,q,d,e,z,r,m,k,w,v]:
        # These linear equations are coefficients of the displayed identities.
        pair = {u:(1,1), d:(3,1), e:(3,2), z:(4,1), r:(5,1),
                m:(6,1), k:(6,2), w:(7,1), v:(8,1)}
        source = eq[-2] if y==q else R[pair[y][0]-1].nth(pair[y][1])
        linear = s.Poly(source.xreplace(sub),y)
        assert linear.degree()==1 and linear.nth(1) in (1,-1,2,-2)
        sub[y] = s.expand(-linear.nth(0)/linear.nth(1))
        work = [p.xreplace({y:sub[y]}) for p in work]
    for cut,targets in [([w,v],[(1+i)**2]),([f],[l*(1+l),o**2,h-l+o/2])]:
        G = s.groebner(work+[p.xreplace(sub) for p in cut],f,h,i,j,l,n,o,
                       order='grevlex',domain=s.QQ)
        assert all(G.reduce(p)[1]==0 for p in targets)
        print('Zero remainders on',cut,targets)
    assert all(s.expand(y.xreplace(sub).xreplace(dict.fromkeys(X[2:9],0))-base[y])==0
               for y in X)

base = dict.fromkeys(X,s.S.Zero)
base.update({u:-1,d:1,z:1,r:-s.S.Half,w:1,v:-s.S.Half})

def lift():
    assert all(p.xreplace(base)==0 for p in eq)
    M = s.Matrix(eq).jacobian(X).xreplace(base)
    assert M.rank()==23
    ker = s.Matrix.hstack(*M.nullspace())
    alpha,beta,rho = s.symbols('alpha beta rho')
    leading = ker*ker[[X.index(y) for y in (a,H,q)],:].inv()*s.Matrix([alpha,beta,rho])
    assert all(leading[X.index(y)]==0 for y in (F,I,L,N,O,k))
    expected = [beta,alpha-2*beta/5,alpha-beta/5,2*alpha-6*beta/5,2*alpha+2*beta/5,
                2*alpha-8*beta/5-rho,2*alpha-2*beta/5-rho,4*alpha-7*beta/5-rho,6*beta/5+rho]
    assert all(s.expand(leading[X.index(y)]-want)==0
               for y,want in zip((J,b,f,i,l,n,o,m,e),expected))
    step = s.Symbol('step')
    def coeff(row,power,degree,series):
        return s.expand(R[row-1].nth(power).xreplace(series)).coeff(step,degree)
    first = {y:base[y]+step*val for y,val in zip(X,leading)}
    assert s.expand(coeff(1,4,2,first)-6*beta**2/5)==0
    Z6 = [F,I,L,N,O,k]
    lead = {y:s.expand(value.subs(beta,0)) for y,value in zip(X,leading)}
    assert [lead[y] for y in [b,f,i,l,n,o,m,e]] == [
        alpha,alpha,2*alpha,2*alpha,2*alpha-rho,2*alpha-rho,4*alpha-rho,rho]
    # Leave the other coordinates at their leading values. The selected
    # six equations have no other nonzero linear terms at the base point.
    series = {y:base[y]+step*lead[y]+(step**2*y if y in Z6 else 0) for y in X}
    tests = [(2,3),(3,3),(4,3),(5,3),(7,3),(6,2)]
    assert all(R[jj-1].nth(ii).diff(y).xreplace(base)==0
               for jj,ii in tests for y in X if y not in Z6)
    target = [0,alpha**2,alpha**2,(alpha-rho)**2,(alpha-rho)**2,
              6*alpha**2-4*alpha*rho+rho**2]
    lhs = [coeff(jj,ii,2,series) for jj,ii in tests]
    assert s.Matrix(lhs).jacobian(Z6).det()!=0
    assert all(s.expand(p.xreplace(dict(zip(Z6,target))))==0 for p in lhs)
    # Every monomial in the two tests below has weighted degree at least 3.
    assert s.expand(R[1].nth(4)-(u*b*F+H*I+N*q))==0
    rhs = i*O+I*o+a*(i*o+I+O)+l*N+L*n+b*(l*n+L+N)
    assert s.expand(R[5].nth(3)-(2*(f*k+F*m)-rhs))==0
    arbitrary = {y:base[y]+step**(1+(y in Z6))*y for y in X}
    for jj,ii,value in [(2,4,rho*(alpha-rho)**2),(6,3,-2*alpha*(4*alpha**2-5*alpha*rho+2*rho**2))]:
        assert all(coeff(jj,ii,D,arbitrary)==0 for D in range(3))
        exact = coeff(jj,ii,3,series).xreplace(dict(zip(Z6,target)))
        assert s.expand(exact-value)==0
    print('Checked (2,4) and (6,3) explicitly. No terms of weight below three.')
    print('Rank 23. Quadratic obstruction 6*beta^2/5. Six second-order coefficients verified.')
    print('Cubic obstructions rho*(alpha-rho)^2 and -2*alpha*(4*alpha^2-5*alpha*rho+2*rho^2).')

if __name__=='__main__':
    check_index(Path(__file__).resolve().parents[1]/'results'/'common116.tsv')
    residue()
    lift()
