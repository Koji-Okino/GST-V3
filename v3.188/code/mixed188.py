"""Mixed node presentations for r=2H+M. Low weights over Q(t)."""
from pathlib import Path
from runpy import run_path
if Path(__file__).with_name("limit.py").exists():
    run_path(str(Path(__file__).with_name("limit.py")))
if not __debug__:
    raise RuntimeError('Run without -O or -OO.')
from functools import cache
from math import factorial,prod,gcd,lcm
from sympy import QQ
from sympy.polys.rings import ring
from flint import fmpz_poly as P

F = QQ.frac_field("t")
t, = F.gens
R,*x = ring(tuple('x'+str(j) for j in range(1,11)),F)
x = [R.one]+x
v = x[10]


def relations():
    """Compute the Q and C generators by triangular reduction in v."""
    images = {x[n]:sum(x[j]*v**(n-j)/(n-j) for j in range(3)) for n in range(3,11)}
    def reduce(f):
        # A relation involving x[10] is composed only once, simultaneously.
        p = f.compose(images)
        g = R.zero
        while p:
            n = p.degree(v)
            z = p.coeff_wrt(v,n)
            if n==0:
                return g+z
            assert n>=3
            b = (n-3)//3
            m = n-3*b
            mon = z*3**b*m*x[3]**b*x[m]
            g += mon
            p -= mon.compose(images)
        return g
    for i in range(6,11):
        f = x[i]
        g=f-reduce(f)
        assert not g.compose(images)
        yield ('Q'+str(i),i,g)
    for i in (4,5):
        for j in range(i,6):
            f=x[i]*x[j]
            g=f-reduce(f)
            assert not g.compose(images)
            yield ('C'+str(i+j),i+j,g)


@cache
def mons(n,h):
    if n==0:
        return (R.one,)
    if n<0 or h==0:
        return ()
    return mons(n,h-1)+tuple(x[h]*z for z in mons(n-h,h))


def power(e,c):
    terms = [R.one]
    for n in range(1,11):
        terms.append(sum(((c+1)*i-n)*x[i]*terms[n-i] for i in range(1,min(e,n)+1))/n)
    return terms


def clear(row,critical):
    D=F.one.denom
    for a in row:
        D=D.lcm(a.denom)
    vals=[(D//a.denom)*a.numer for a in row]
    den=P([int(c*lcm(*(int(a.denominator) for a in D.to_dense()))) for c in reversed(D.to_dense())])
    assert den
    critical.update(int(z) for z,m in den.roots() if z>=10)
    L=lcm(*(int(c.denominator) for z in vals for c in z.to_dense()))
    return [P([int(a*L) for a in reversed(z.to_dense())]) for z in vals]


def pivots(rows):
    """Return basis row indices and a finite superset of exceptional integers."""
    piv={}
    critical=set()
    for k,row in enumerate(rows):
        v=clear(row,critical)
        # Work with primitive rows over Z[t]. Every division is recorded.
        while True:
            j=next((j for j,q in enumerate(v) if q),None)
            if j is None:
                break
            g=v[j]
            for q in v[j+1:]:
                g=g.gcd(q)
                if g.is_one(): break
            if g.degree()>0:
                critical.update(int(z) for z,m in g.roots() if z>=10)
            assert all(not q%g for q in v)
            v=[q//g for q in v]
            if j not in piv:
                piv[j]=(k,v)
                critical.update(int(z) for z,m in v[j].roots() if z>=10)
                break
            u=piv[j][1]
            v=[a*u[j]-b*v[j] for a,b in zip(v,u)]
    return sorted(k for k,v in piv.values()),critical


def valid(H,M):
    return gcd(H,M)==1 and H*M>3*H+2*M


def low(H,M):
    if H and M:
        assert valid(H,M)
    # A zero parameter is the larger generator t >= 10.
    smaller=H and (not M or H<M)
    e=H if smaller else M
    other=M if smaller else H
    c=F(M or t)/(H or t)
    big=power(e,c if smaller else 1/c)
    raw=big if smaller else [x[i] if i<=e else R.zero for i in range(11)]
    C=(c+1)*(c+2)/2
    scale=[1,(c+1)/C,1/C]+[(-1)**(i-2)*prod(c-j for j in range(i-2))*C/factorial(i-3)
                             for i in range(3,11)]
    sub={x[i]:raw[i]*scale[i] if i<=2 else raw[i]/scale[i] for i in range(1,11)}
    rel=[(key,i,g.compose(sub)) for key,i,g in relations()]
    out=[]
    for w in range(6,11):
        basis=[h for h,wt,f in rel if wt==w]
        start=[b*big[n] for n in range((other or 10)+1,w+1) for b in mons(w-n,e)]
        start+=[f*b for _,i,f in rel if i<w for b in mons(w-i,e)]
        polys=start+[f for _,i,f in rel if i==w]
        mon=sorted(set().union(*(p.keys() for p in polys)))
        mat=[[p.get(j,F.zero) for j in mon] for p in polys]
        idx,crit=pivots(mat)
        assert not [n for n in crit if valid(H or n,M or n)], (H,M,w,crit)
        out.extend(basis[j-len(start)] for j in idx if j>=len(start))
    return out



def prediction(H,M):
    if H==3:
        end,cap=8,7
    elif H==4:
        end,cap=9,8
    elif H==5:
        end,cap=(9 if M==6 else 10),9
    elif M==4:
        end,cap=7,8
    else:
        end,cap=min(H+4,M+3),10
    return ['Q'+str(i) for i in range(6,end+1)]+['C'+str(i) for i in range(8,cap+1)]


if __name__=='__main__':
    jobs=[(3,0),(4,0),(5,0),(0,4),(0,5),(0,6)]+[(H,M) for H in range(3,10)
               for M in range(4,10) if valid(H,M) and (H<6 or M<7)]
    assert len(jobs)==18
    print("H M generators through weight 10")
    for H,M in jobs:
        data=low(H,M)
        assert sorted(data)==sorted(prediction(H or 10,M or 10))
        print(H or 't',M or 't',*data,flush=True)
    print("Six families at all admissible t >= 10 and twelve fixed pairs verified.")
