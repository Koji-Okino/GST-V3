"""Recompute Section 4. Use the second ray construction in joint116.
Test every named witness by membership among all hits at the relevant stage.
"""
import limit
import csv
import re
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
from joint116 import key, rays
from sympy import Matrix

marks = 'GKM'
quad = 'FHIJLNO'
splits = 'AB' + quad
residual = '-----QZPSWV'
labels = splits + residual[5:]
blocks = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
E = {y: tuple(int((i in b) != ('5' in b)) for i in '1234') for y,b in blocks.items()}
R = [(0,0,0,1), (0,0,1,0), (0,0,1,-1), (0,-1,1,0), (-1,0,0,1),
     (0,-1,1,1), (0,-1,1,-1), (-1,0,1,1), (-1,0,-1,1),
     (1,-1,0,-1), (1,-1,1,0)]
tracked = [c[0]+y for c,y in key]
assert set(tracked) == {c+y for c in marks for y in labels} - {'GP','KQ','MZ','MS'}

def dot(a,b):
    return sum(i*j for i,j in zip(a,b))

def plane(r):
    return ''.join(y for y,v in E.items() if not dot(v,r))

pi = list(map(plane,R))
planes = {}
for tri in combinations(E.values(),3):
    ker = Matrix(tri).nullspace()
    if len(ker) == 1:
        vec = tuple(int(t) for t in ker[0]*lcm(*(v.q for v in ker[0])))
        assert max(map(abs,vec)) <= 2
        planes[plane(vec)] = vec
assert len(planes) == 45

def basis(rows):
    """Fraction-free elimination, with first nonzero column as pivot."""
    pivots = {}
    for v in rows:
        for j in range(len(v)):
            if v[j]:
                if j not in pivots:
                    div = gcd(*v)
                    pivots[j] = tuple(k//div for k in v)
                    break
                u = pivots[j]
                v = tuple(u[j]*x-v[j]*y for x,y in zip(v,u))
    return tuple(pivots.values())

@cache
def spanned(rows,v):
    A = basis(rows)
    return len(basis(A+(v,))) == len(A)

@cache
def thresholds(flag):
    out = {}
    previous = 0
    for mask in flag+(2047,):
        layer = [j for j in range(11) if (mask^previous)>>j & 1]
        active = tuple(r for j,r in enumerate(R) if mask>>j & 1)
        for name in sorted(planes):
            if name not in out and spanned(active,planes[name]):
                out[name] = layer[0]
        previous = mask
    assert len(out) == 45
    return out

class Vec(tuple):
    """Orders on rays or coefficients of a rational linear form."""
    def __add__(self,other):
        return Vec(a+b for a,b in zip(self,other))
    def __sub__(self,other):
        return Vec(a-b for a,b in zip(self,other))
    def __rmul__(self,n):
        return Vec(n*a for a in self)

def exceeds(a,b,strict_b=False):
    return (strict_b or a!=b) and all(i>=j for i,j in zip(a,b))

@cache
def joint(flag,supports):
    indices, raw = rays(marks,flag,supports)
    n = len(indices)
    if not n and not flag:
        return 0,'zero'
    if not raw or any(not any(col) for col in zip(*raw)):
        return 0,'infeasible'  # Zero usable rays when positivity fails.
    zero = Vec([0]*len(raw))
    u = dict.fromkeys((c+y for c in marks for y in labels+marks+'-'),zero)
    for i,j in enumerate(indices):
        u[tracked[j]] = Vec(v[i] for v in raw)
    x = {y:u['M'+y] for y in labels+marks+'-'}
    g = {y:x[y]-u['G'+y] for y in splits}
    lam = g['N']-g['I']+g['H']-g['L']
    x['Z'] = g['H']+g['I']-g['L']+u['GZ']
    x['S'] = g['A']+g['F']-g['I']+u['GS']
    tau = [sum((x[y] for y in p+r),lam if j==2 else zero)
           for j,(p,r) in enumerate(zip(pi,residual))]
    D = {}
    for c in marks:
        orders = {tau[j]-sum((u[c+y] for y in p+r),zero)
                  for j,(p,r) in enumerate(zip(pi,residual)) if c not in p}
        assert len(orders) == 1
        D[c] = orders.pop()
    failed = {}
    for p,j in thresholds(flag).items():
        for c in marks:
            if c not in p and exceeds(sum((u[c+y] for y in p),D[c]),tau[j]):
                failed[c] = True
    if failed:
        return len(raw),''.join(failed)
    return len(raw),(u,x,lam,tau,D,zero)

@cache
def derivative_space(c):
    """Restrict coordinate forms to the kernel of (21), with unscaled rows."""
    terms = [y for y in labels if c+y in tracked] + [p for p in pi if c in p]
    eq = []
    for row,p,r in zip(R,pi,residual):
        w = dot(row,E[c])
        eq.append(list(row)+[(-w*int(t in p+r) if w else -int(t==p)) for t in terms])
    K = Matrix.hstack(*Matrix(eq).nullspace())
    rows = {}
    for j,t in enumerate(terms,4):
        vals = K.row(j)
        denom = lcm(*(v.q for v in vals))
        rows[t] = tuple(int(v*denom) for v in vals)
    return rows

def contradictions(forms,bounds,positive=None):
    """Status 1 is exact, 0 weak and -1 strict. Test rational dependence."""
    hits = set()
    for y,(a,status) in bounds.items():
        if status != 1 or (positive is not None and not exceeds(a,positive)):
            continue
        small = tuple(forms[t] for t,(b,q) in bounds.items() if exceeds(a,b,q<0))
        if spanned(small,forms[y]):
            hits.add(y)
    return hits

def derivatives(delta,u,x,lam,tau,D,zero):
    hits = set()
    for c in marks:
        forms = derivative_space(c)
        bounds = {}
        for t in forms:
            if len(t) == 1:
                bounds[t] = u[c+t],(-1 if delta[c+t]==2 else 1)
            else:
                j = pi.index(t)
                r = residual[j]
                b = tau[j]-D[c]-sum((u[c+y] for y in t+r),zero)
                bounds[t] = b,(-1 if c+r not in tracked and delta[c+r] else 1)
        hits.update('deriv:'+c+':'+name for name in contradictions(forms,bounds,zero))
    return hits

def reductions(delta,u,x,lam,tau,D,zero):
    for c,B,J,L,Z in [('G','B','H','L','Z'),('K','A','J','I','S')]:
        I = 'I' if c=='G' else 'L'
        if (all(delta[c+y]==1 and u[c+y]==u[c+'F'] for y in 'FHIJL')
            and not any(delta[c+y] for y in 'ABNOWV') and x[B]+x['F']==x[J]+x[I]):
            return 'scale'+c
        if ([y for y in splits if delta['M'+y]]==[L]
            and x[Z]+x[L]==zero and delta[c+L]):
            return 'Lonly'+c

def linear_forms():
    # Basis: one, a,b, slopes, constant terms, r,p.
    one,a,b,f,h,i,j,l,n,o,*rest = [Vec(int(t==k) for t in range(19)) for k in range(19)]
    r,p = rest[-2:]
    diff = n-o
    forms = {'constant':one,'r':r,'p':p,'lambda':h-j-one+diff}
    starts = {'A':-1*a, 'B':-1*b, **dict(zip(quad,rest[:7])),
              'Q':h+i+f-b+2*one-2*n, 'P':j+l+f-a-one-2*o,
              'W':i+2*b+one-2*diff, 'V':-1*l-2*diff-2*a}
    for y,w in starts.items():
        forms[y+'0'] = w
        if y in quad:
            slope = dict(zip(quad,[f,h,i,j,l,n,o]))[y]
            inc = slope+one
            forms[y+'d0'],forms[y+'d1'] = slope,slope+2*one
        else:
            inc = {'Q':2,'P':2,'W':-1}.get(y,1)*one
        forms[y+'1'] = w+inc
    forms.update({'h-r':h-r, 'j+2-p':j+2*one-p, 'Z':h+i-f+b, 'S':j+l-f+a+one})
    assert len(forms)==48 and len(basis(forms.values()))==19
    return forms

affine = linear_forms()

def coefficients(delta,u,x,lam,tau,D,zero):
    def known(c,y):
        return x[y]-u[c+y]
    r,p = known('G','H')-known('G','Q'),known('K','J')-known('K','P')
    bounds = {'constant':(zero,1),'r':(r,1),'p':(p,1),'lambda':(lam,1)}
    for c,end in [('G','0'),('K','1')]:
        for y in splits+'QPWV':
            bounds[y+end] = known(c,y),(-1 if c+y not in tracked and delta[c+y] else 1)
        for y in quad:
            m = max(delta[c+y],delta['M'+y])
            bounds[y+'d'+end] = x[y],(0,1,-1)[m]
    for y in 'ZS':
        bounds[y] = x[y],(-1 if delta['M'+y] else 1)
    for name,source,rp in [('h-r','Ld0',r),('j+2-p','Id1',p)]:
        value,status = bounds[source]
        bounds[name] = lam+value-rp,status
    assert bounds.keys()==affine.keys()
    return {'coef:'+name for name in contradictions(affine,bounds)}

def decide(flag,delta,plane_counts):
    supports = tuple(frozenset(y for y in labels if delta[c+y] and c+y in tracked)
                     for c in marks)
    n,data = joint(flag,supports)
    if isinstance(data,str):
        if data[0] in marks:
            plane_counts[''.join(sorted(data))] += 1
            return n,{'plane'+data[0]}
        return n,{data}
    if (found:=derivatives(delta,*data)):
        return n,found
    if (found:=reductions(delta,*data)):
        return n,{found}
    return n,coefficients(delta,*data) or {'pass'}

def main():
    path = Path(__file__).resolve().parents[1]/'results'/'assignments.tsv'
    counts = Counter()
    plane_counts = Counter()
    with path.open(encoding='ascii',newline='') as src:
        rows = csv.reader(src,delimiter='\t')
        next(rows)
        for line,(f,g,k,m,n,recorded) in enumerate(rows,2):
            flag = () if f=='-' else tuple(sum(1<<(int(i)-1) for i in t.split(','))
                                            for t in f.split('/'))
            delta = Counter({c+y:int(d or 1) for c,t in zip(marks,[g,k,m])
                             for y,d in re.findall(r'([A-Z])(2?)',t)})
            size,hits = decide(flag,delta,plane_counts)
            goal = 'pass' if recorded.split(':')[0] in {'retain','single','triple','six'} else recorded
            assert size == int(n) and goal in hits,(line,f,g,k,m,n,recorded,size,hits)
            counts[goal.split(':')[0]] += 1
    print('All ray counts, first applicable stages and named witnesses agree.')
    print(' '.join(f'{key}={counts[key]}' for key in sorted(counts)))
    print('Plane failures by exact mark set',sorted(plane_counts.items()))
    assert plane_counts == {'G':539,'K':539,'GK':168,'M':187}
    assert counts==dict(zero=16,infeasible=14,planeG=653,planeK=593,planeM=187,
                        deriv=1651,scaleG=30,scaleK=30,LonlyG=12,LonlyK=12,coef=207,
                        **{'pass':1183})
    assert sum(counts.values())==4588 and counts['pass']==1183
    assert counts['zero']==16 and counts['infeasible']==14
    print('Section 4 exclusions 3375/3375. Passed to Section 5 1183/1183.')

if __name__=='__main__':
    main()
