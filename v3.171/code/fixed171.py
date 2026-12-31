"""A second exact route for all 21 rational record sets in Section 2's example."""
import limit
import sympy as s
from itertools import combinations
from functools import reduce
from five171 import labels,root
from csv import DictReader
from example171 import t, form, projection, kernel, solve, p, P

def project_pair(v,records):
    c=kernel([{z:(v[z][1] if d==0 else -v[z][0])*t**j for z in records}
              for d in (0,1) for j in range(5)],records)
    assert len(c)==1
    f,g=form(c[0][:5]),form(c[0][5:])
    assert max(s.degree(u,t) for u in (f,g))==4 and s.degree(s.gcd(f,g),t)==0
    return f,g

def lift(v,records,f,g,a,b,h,point=None):
    # In the basis ending with v_b,v_a recover (B f,B g,H) or (A f,A g,G).
    d=9-int(p[labels.index(a if h==2 else b)])
    def beta(z):
        i=next(j for j in (0,1) if v[z][j])
        return v[z][h]*(f,g)[i]/v[z][i]
    fs=[{z:-t**j*beta(z) for z in records} for j in range(d-3)]
    fs+= [{z:t**j for z in records} for j in range(d+1)]
    if point is not None:
        # The light split 13 contributes one more scalar equation.
        fs0=[-t**j*beta('13') for j in range(d-3)]+[t**j for j in range(d+1)]
        row=[s.expand(q).coeff(t,d) if point==s.oo else q.subs(t,point) for q in fs0]
    rows=[[s.rem(u[z],q,t).coeff(t,k) for u in fs] for z,q in records.items() for k in range(2)]
    if point is not None:
        rows.append(row)
    c=s.Matrix(rows).nullspace()
    if len(c)!=1:
        return None
    return form(c[0][:d-3]),form(c[0][d-3:])

def recover(records,a,b):
    M,v=projection(a,b)
    f,g=project_pair(v,records)
    assert {a,b} >= {'23'} and len(records)==5
    # All completions descend to Q by the bound one and Theorem 2.
    fib=s.expand(f*v['13'][1]-g*v['13'][0])
    roots=list(s.ground_roots(fib,t))
    if s.degree(fib,t)<4:
        roots.append(s.oo)
    good=set()
    for point in roots:
        if point!=s.oo and any(z.subs(t,point)==0 for z in records.values()):
            continue
        H1,H2=(lift(v,records,f,g,a,b,h,point) for h in (2,3))
        if H1 is None or H2 is None:
            continue
        B,H=H1
        A,G=H2
        if A==0 or B==0:
            continue
        F=[s.expand(z) for z in M*s.Matrix([A*B*f,A*B*g,A*H,B*G])]+[s.Integer(0)]
        if max(s.degree(q,t) for q in F)!=9 or s.degree(reduce(s.gcd,F),t)>0:
            continue
        if s.Matrix([[q.coeff(t,i) for i in range(10)] for q in F[:4]]).rank()!=4:
            continue
        for z,w in zip(labels,p):
            diff=[F[i]-F[j] for i,j in combinations(range(5),2)
                  if (str(i+1) in z)==(str(j+1) in z)]
            poly=reduce(s.gcd,diff)
            if 9-max(s.degree(q,t) for q in diff)+s.degree(poly,t)!=int(w):
                break
            if z in records and s.rem(poly,records[z],t)!=0:
                break
        else:
            c=next(q.coeff(t,i) for q in F for i in range(10) if q.coeff(t,i)!=0)
            good.add(tuple(s.expand(q/c) for q in F))
    return good

if __name__=='__main__':
    reference=solve('34','35',{k:P[k] for k in ('12','14','15','24','25')})
    with (root/'results/five171.tsv').open(encoding='ascii',newline='') as f:
        rows=[r for r in DictReader(f,delimiter='\t') if r['profile']==p and '23' not in r['observed'].split(',')]
    assert len(rows)==21
    for i,row in enumerate(rows):
        assert row['bound']=='1' and row['lower']==row['N']=='4'
        records={k:P[k] for k in row['observed'].split(',')}
        ans=recover(records,row['a'],row['b'])
        assert ans=={tuple(reference)},(i,row,len(ans))
    print('All 21 sets omitting cubic split 23 reconstruct the same tuple via degree four.')
