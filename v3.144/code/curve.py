"""Modular reconstruction from liftable ordinary nodes and exhaustive triple locus."""
from net import net, p, s, t, R, T, UP, nmod_mat, marks, quadratic, hessians, univar
from functools import reduce
from pathlib import Path
import json, hashlib

centers=[((-a)%p,b,3 if i<3 else 4) for i,(a,b) in enumerate([
    (220,9257),(4424,5057),(8029,4532),(5347,9438),(3502,8108),
    (9858,6281),(7293,4080),(2596,2051),(1471,893)])]
mon=[(i,j) for i in range(22) for j in range(22-i)]


def interpolate():
    W,G,line=net()
    H=hessians(W)
    A,B=[[f.derivative(x) for f in W] for x in ('s','t')]
    D=[A[i-2]*B[i-1]-A[i-1]*B[i-2] for i in range(3)]
    J=sum(f*d for f,d in zip(W,D))
    points=[]
    for a in range(312):
        pol=univar(J.subs({'s':a}))
        if not pol: continue
        for b,e in pol.roots():
            b=int(b)
            if e!=1 or (a,b) in marks: continue
            c,d,f=[int(g(a,b)) for g in D]
            if not f: continue
            u,v=[h*pow(f,-1,p)%p for h in (c,d)]
            if not (u+line[1]*v+line[2])%p: continue
            if any(not g(u,v) for g in H): continue
            aa,bb,cc=quadratic(W[0]*u+W[1]*v+W[2],a,b)
            if (bb*bb-4*aa*cc)%p:
                points.append((a,b,u,v))
    points.sort()
    M=nmod_mat([[pow(u,i,p)*pow(v,j,p)%p for i,j in mon] for a,b,u,v in points],p)
    C,k=M.rref()
    print('Jacobian bidegrees',J.degrees(),'retained rows',len(points),'rank',k,'columns',len(mon))
    assert k==252
    piv=[next(j for j in range(253) if C[i,j]) for i in range(k)]
    j=next(i for i in range(253) if i not in piv)
    col=[int(i==j) for i in range(253)]
    for i,h in enumerate(piv):
        col[h]=int(-C[i,j])
    assert not any((M*nmod_mat([[x] for x in col],p)).entries())
    assert col[-1]
    col=[x*pow(col[-1],-1,p)%p for x in col]
    path=Path(__file__).resolve().parents[1]/'data'/'residual.json'
    data={'monomials': [list(e) for e in mon],'coefficients': col,'points':[list(e) for e in points]}
    assert path.is_file()
    assert json.loads(path.read_text())==data
    print('Normalized coefficients and lifts',hashlib.sha256(path.read_bytes()).hexdigest())
    return R.from_dict(dict(zip(mon,col)))


def initial(f,d):
    assert min(sum(e) for e in f.to_dict())==d
    z=UP([int(f.to_dict().get((i,d-i),0)) for i in range(d+1)],p)
    assert z.degree()==d and z.gcd(z.derivative()).degree()==0


def common(fs):
    return reduce(lambda a,b:a.gcd(b),fs)


def triple(h):
    # The variables of R here are the two mixed-coordinate ratios u and v.
    assert h.total_degree()==21
    top=R.from_dict({e:int(c) for e,c in h.to_dict().items() if sum(e)==21})
    initial(top,21)
    print('The degree-21 binary top form has 21 distinct projective roots.')
    hu,hv=[h.derivative(x) for x in ('s','t')]
    tests=[hu,hv,hu.derivative('s'),hu.derivative('t'),hv.derivative('t')]
    res=[univar(h.resultant(f,'s')) for f in tests]
    g=common(res)
    print('Five resultant degrees',*(r.degree() for r in res),'gcd degree',g.degree())
    assert g==reduce(lambda a,b:a*b,[(T-v)**(3 if d==3 else 8) for u,v,d in centers])
    for u,v,d in centers:
        polys=[univar(f.subs({'t':v}).compose(t,s)) for f in [h]+tests]
        r=common(polys)
        assert r==(T-u)**(d-2)
        initial(h.compose(s+u,t+v),d)
        print('u v order',u,v,d,'slice exponent',d-2,'squarefree initial form')


if __name__=='__main__':
    triple(interpolate())
