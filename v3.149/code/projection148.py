"""Rule out singleton projections with seven marks and total multiplicity ten.
Use the v3.147 enumeration and exact integer-polynomial and residue calculations.
"""
import limit
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from flint import fmpz, fmpz_poly as Poly, nmod_mat, nmod_poly
from projection147 import survivors, profiles, packets, check, diagonal

zero, one, k = Poly([]), Poly([1]), Poly([0,1])
a, b, d = 1-k*k, 2*k, 1+k*k
forbidden = k*a*d
assert a*a + b*b == d*d


def choices():
    for word, c, m, heights in survivors():
        options = [packets(m[q], heights[q].get(0,0), heights[q].get(1,0)) for q in m]
        for p in product(*options):
            rows = tuple(sorted(q+(v,) for q,r in zip(m,p,strict=True) for v in r))
            if sum(r[3]!=1 for r in rows)>4:
                continue
            status = check(rows,heights)
            if status not in ('free','linear') or not diagonal(c,m,heights,p):
                continue
            if word=='220000222222011' and c in ((2,4),(3,4)):
                continue
            yield word,c,m,heights,dict(zip(m,p,strict=True)),status


def assignments(m,heights,packet):
    # One string per normalization place, with the empty string for no split.
    H = {}
    for q in m:
        labels = [('00','01','11')[x] for x in packet[q]]
        for h in (0,1):
            n = heights[q].get(h,0)-sum(z.count(str(h)) for z in labels)
            assert n>=0
            labels += [str(h)]*n
        labels += ['']*(m[q]-len(labels))
        assert len(labels)==m[q]
        H[q] = tuple(labels)
    double = [tuple(int(j!=i) for j in range(3)) for i in range(3)]
    single = [tuple(int(j==i) for j in range(3)) for i in range(3)]
    assert m == dict.fromkeys(double,2) | dict.fromkeys(single+[(1,1,1)],1)
    for i in range(3):
        # After reindexing, the double mark opposite the i-th axis is at +/-sqrt(-1).
        h1,h2 = H[double[i]]
        if h1!=h2:
            continue
        j,l = sorted(set(range(3))-{i})
        for A in sorted(set(permutations(H[double[j]]))):
            for B in sorted(set(permutations(H[double[l]]))):
                yield A+B+(h1,)+tuple(H[q][0] for q in ((1,1,1),single[l],single[j],single[i]))


# Quotient coordinates [X:Y], evaluated in order 1,-1,0,infinity,k,-k,1/k,-1/k.
# At the missing pair +i,-i take the real and imaginary coefficient rows.
nodes = [(one,one),(-one,one),(zero,one),(one,zero),(k,one),(-k,one),(one,k),(-one,k)]
marks = [(0,1,1)]*2 + [(1,0,1)]*2 + [(1,1,1),(0,1,0),(1,0,0),(0,0,1)]


def coordinate(j):
    X,Y = nodes[j]
    u,v,w = b*d*(Y*Y-X*X), 2*a*d*X*Y, a*b*(Y*Y+X*X)
    assert a*a*u*u + b*b*v*v == d*d*w*w
    row = (u*(v+w), v*(u+w), w*(u+v))
    z = row[marks[j].index(1)]
    assert z and row==tuple(v*z for v in marks[j])
    return z


def basis(j,n):
    X,Y = nodes[j]
    values = [X**r*Y**(n-r) for r in range(n+1)]
    if Y==1:
        dr = [zero] + [r*X**(r-1) for r in range(1,n+1)]
    else:
        assert X==1 or X==-1
        dr = [(n-r)*X**r*Y**(n-r-1) for r in range(n)] + [zero]
    return values,dr


@lru_cache(None)
def constraints(j,label):
    if not label:
        return []
    h = int(label[0])
    s = sum(map(int,label))
    pair = len(label)==2
    same = pair and s!=1
    if j==-1:
        # At X=i,Y=1 the coordinates are i*g*(1,1,0).
        g = 4*a*b*d*d
        def component(n,l,deriv=False):
            shift = int(deriv)
            return [one*(r if deriv else 1)*(1,0,-1,0)[(r-shift-l)%4] for r in range(n+1)]
        def product_row(l,deriv=False):
            return (component(9,l,deriv)
                    + [-h*g*v for v in component(5,l-1,deriv)]
                    + [-h*g*g*v for v in component(1,l,deriv)])
        rows = [product_row(l) for l in range(2)]
        if pair:
            rows += [[zero]*10+component(5,l)+[-s*g*v for v in component(1,l-1)]
                     for l in range(2)]
        if same:
            rows += [product_row(l,True) for l in range(2)]
        return rows
    z = coordinate(j)
    M,M1 = basis(j,9)
    T,T1 = basis(j,5)
    L,L1 = basis(j,1)
    rows = [M + [-h*z*v for v in T] + [h*z*z*v for v in L]]
    if pair:
        rows.append([zero]*10+T+[-s*z*v for v in L])
    if same:
        rows.append(M1+[-h*z*v for v in T1]+[h*z*z*v for v in L1])
    return rows


def exact(u,v):
    q,r=divmod(u,v)
    assert not r
    return q


def content(seq):
    g=zero
    for v in seq:
        if v:
            g=g.gcd(v)
    return g


def strip(g):
    assert g
    while True:
        h = g.gcd(forbidden)
        if h.degree()==0:
            return g
        g = exact(g,h)


def minors(matrix):
    # Bareiss elimination with full pivoting when the current column is zero.
    # The last column contains full minors extending one fixed submatrix.
    rows = [list(r) for r in matrix]
    cols = len(rows[0])
    den,history,order = one,[],list(range(cols))
    for i in range(cols-1):
        j,h = next((j,h) for h in range(cols-i) for j,r in enumerate(rows) if r[h])
        if h:
            for r in rows+history:
                pos=len(r)-(cols-i)
                r[pos],r[pos+h] = r[pos+h],r[pos]
            order[i],order[i+h] = order[i+h],order[i]
        R = rows.pop(j)
        history.append(R)
        rows = [[exact(z*R[0]-t*r[0],den) for t,z in zip(R[1:],r[1:],strict=True)] for r in rows]
        den = R[0]
    g = content([r[0] for r in rows])
    if g:
        return strip(g),None
    # The full minors vanish identically. Form signed cofactors of the chosen rows.
    v = [den]
    for r in history[::-1]:
        v.insert(0,exact(-sum(x*y for x,y in zip(r[1:],v,strict=True)),r[0]))
    v = [v[order.index(i)] for i in range(cols)]
    assert all(not sum(x*y for x,y in zip(v,r,strict=True)) for r in matrix)
    c=content(v)
    assert strip(c).degree()==0
    return None,[exact(x,c) for x in v]


def discriminant(v):
    M,T,L = v[:10], v[10:16], v[16:18]
    return [sum((u*T[n-i] for i,u in enumerate(T) if 0<=n-i<=5),zero)
            -4*sum((u*M[n-i] for i,u in enumerate(L) if 0<=n-i<=9),zero)
            for n in range(11)]


def gradient(D):
    X=[D[i+1]*(i+1) for i in range(10)]
    Y=[D[i]*(10-i) for i in range(10)]
    cols = [[zero]*i+r+[zero]*(5-i) for r in (X,Y) for i in range(6)]
    return [list(r) for r in zip(*cols,strict=True)]


@lru_cache(None)
def residue(coeffs):
    # An irreducible primitive f and a prime with a simple root of f mod p.
    for p in range(1009,10000,2):
        if not fmpz(p).is_prime():
            continue
        f = nmod_poly(list(coeffs),p)
        if f.degree()!=len(coeffs)-1 or f.gcd(f.derivative()).degree()!=0:
            continue
        roots = sorted(int(r) for r,e in f.roots())
        if roots:
            return p,roots[0]
    raise AssertionError('no residue found')


def eliminate(matrix,f):
    p,u = residue(tuple(f.coeffs()))
    assert int(f(u)%p)==0
    A = nmod_mat([[int(x(u)%p) for x in r] for r in matrix],p)
    K,dim=A.nullspace()
    if dim==0:
        return 'full'
    assert dim==1
    D=discriminant([one*int(K[j,0]) for j in range(18)])
    C=nmod_mat([[int(x[0]%p) for x in r] for r in gradient(D)],p)
    if C.rank()==12:
        return 'gradient'
    assert f.degree()==2 and f[1]**2-4*f[0]*f[2]<0
    return 'nonreal'


@lru_cache(None)
def certify(labels):
    rows = [r for j,z in zip((0,1,2,3,-1,4,5,6,7),labels,strict=True) for r in constraints(j,z)]
    all10 = labels[:5]+labels[4:]
    assert sum(map(len,all10))==17
    assert len(rows)==17+sum(z in ('00','11') for z in all10)
    g,v=minors(rows)
    stage='linear'
    if v is not None:
        if not any(v[16:]):
            return 'zero L',0,0,0
        D=discriminant(v)
        c=content(D)
        assert strip(c).degree()==0
        g,_=minors(gradient([exact(x,c) for x in D]))
        assert g
        stage='gradient'
    outcomes=Counter(eliminate(rows,f) for f,e in g.factor()[1])
    return stage,outcomes['full'],outcomes['gradient'],outcomes['nonreal']


def main():
    initial,final,statistics,flags = Counter(),Counter(),Counter(),Counter()
    for w,c,m,h,p,status in choices():
        initial[w,c]+=1
        if len(c)==1 and len(m)==7 and sum(m.values())==10:
            labels=list(assignments(m,h,p))
            assert labels
            for assignment in labels:
                stage,left,right,other=certify(assignment)
                statistics[stage,'assignments']+=1
                statistics[stage,'full']+=left
                statistics[stage,'gradient']+=right
                statistics[stage,'nonreal']+=other
                flags[stage,bool(left+right+other)]+=1
        else:
            final[w,c]+=1
    assert len(initial)==434 and sum(initial.values())==1091
    for t in ('linear','zero L','gradient'):
        print(t, 'constant and nonconstant',flags[t,False],flags[t,True],
              'residue exclusions by full and gradient rank',statistics[t,'full'],statistics[t,'gradient'],'nonreal',statistics[t,'nonreal'])
    print('Assignments',sum(flags.values()),'distinct',certify.cache_info().currsize)
    count=Counter(w for w,c in final)
    distribution=Counter(count[w] for w in profiles)
    print('Remaining choices',sum(final.values()),'centers',len(final),'birational',10940-len(final))
    print('Remaining centers by size',sorted(Counter(len(c) for w,c in final).items()))
    print('Profiles',sorted(distribution.items()))
    assert (flags['linear',False], flags['linear',True], flags['zero L',False],
            flags['gradient',False],flags['gradient',True]) == (2638,237,4,20,16)
    assert (statistics['linear','full'],statistics['linear','gradient'],
            statistics['gradient','gradient'],statistics['gradient','nonreal']) == (76,170,10,16)
    assert Counter(len(c) for w,c in final)=={1:184,2:65}
    assert len(final)==249 and sum(final.values())==361
    assert distribution=={0:768,1:157,2:26,3:12,4:1}


if __name__=='__main__':
    main()
