"""Optional reconstruction of the seven scalar matrices and their rank certificates."""
from pathlib import Path
from runpy import run_path
from functools import reduce
from flint import fmpz_poly as ZP, nmod_mat as NMat
shared=run_path(str(Path(__file__).with_name('small189.py')))
for _name in ('rows','C','y','prod','permutations','combinations','sets','symbols','steps','zero'):
    globals()[_name]=shared[_name]

def six_minor_data():
    # The linear part of x_k is -6 y_k/k for k<=6. Newton's identity
    # gives the degree-two part of y_l (l>6). Scale all entries by 10.
    replacement={l:sum((60//a)*y[a]*y[l-a] for a in range(2,7)
                       if 2<=l-a<=6) for l in range(7,10)}
    def split(f):
        a=b=zero
        for k,v in f.to_dict().items():
            degree=sum(k[5:]); hi=sum(k[10:])
            assert degree>0
            if degree+hi>2: continue
            z=C.from_dict({k[:10]+(0,0,0):v})
            if hi:
                b=b+z*replacement[next(j for j in range(7,10) if k[j+3])]
            elif degree==1:
                a=a+10*z
            else:
                b=b+10*z
        return a,b
    blocks=[[split(f) for f in row] for row in rows]
    for I in sets:
        # product in a dual number ring. Only lengths 4 and 5 are needed.
        det=zero
        for p in permutations(range(4)):
            sign=(-1)**sum(p[r]>p[t] for r,t in combinations(range(4),2))
            a,b=C.constant(sign),zero
            for r,h in zip(I,p):
                c,d=blocks[r][h]
                a,b=a*c,a*d+b*c
            det=det+a+b
        yield sets[I],[(k[:4],k[5:],k[4],v) for k,v in det.to_dict().items()]

def coefficient_rows(h):
    M={}
    for index,(_,terms) in enumerate(six_minor_data() if h==6 else symbols(h)[1]):
        for name,t,k,x in terms:
            if h!=6 and max(t)>(7 if h==0 else 6): continue
            M.setdefault((index,t),{}).setdefault(name,ZP([]))[int(k)]=x
    names=sorted({v for r in M.values() for v in r})
    assert steps[h%6][1] in names
    if h==6:
        cc,bc=(0,0,2,0),(0,1,1,0)
        assert len(names)==51 and cc in names
        for r in M.values():
            assert 15*r.get(cc,ZP([]))==ZP([-36,4])*r.get(bc,ZP([]))
        names.remove(cc)
    N=[[M[v].get(x,ZP([])) for x in names] for v in sorted(M)]
    assert (len(N),len(names))==[(35,14),(57,10),(88,4),(129,2),(127,2),(33,1),(64,50)][h]
    return N

def determinant(M):
    # Fraction-free elimination. Retain the complete determinant up to sign.
    index=ZP([1])
    for _ in range(2):
        clean=[]
        for r in M:
            g=reduce(lambda a,b:a.gcd(b),r)
            assert g
            index=index*g
            clean.append([v//g for v in r])
        M=[list(r) for r in zip(*clean)]
    prev=ZP([1])
    for k in range(len(M)-1):
        j=next(j for j in range(k,len(M)) if M[j][k])
        M[j],M[k]=M[k],M[j]
        pivot=M[k][k]
        for i in range(k+1,len(M)):
            for z in range(k+1,len(M)):
                a,b=divmod(pivot*M[i][z]-M[i][k]*M[k][z],prev)
                assert not b
                M[i][z]=a
        prev=pivot
    return M[-1][-1]*index

for h in range(7):
    N=coefficient_rows(h)
    common=ZP([])
    for z in (101,271,193):
        N=N[z%len(N):]+N[:z%len(N)]
        E,rk=NMat([[int(x(z))%65521 for x in r] for r in N],65521).transpose().rref()
        assert rk==len(N[0])
        selected=[N[next(j for j in range(len(N)) if E[i,j])] for i in range(rk)]
        D=determinant(selected)
        assert D
        common=common.gcd(D)
        if all(u<8 for u,_ in common.roots()):break
    assert common and all(u<8 for u,_ in common.roots())
    print('Scalar test',h+1,'rank',rk,'gcd degree',common.degree(),'no integer root >= 8',flush=True)
