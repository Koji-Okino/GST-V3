"""Check all three integer slices, both gcds and separation on the line v=2."""
import limit
import json
from pathlib import Path
from endpoint137 import tests, mons, W, fmpz_poly as Poly, interpolate, exact

data=Path(__file__).resolve().parents[1]/'data'


def specialized(polys,axis,a):
    rows=[]
    for _,f in polys:
        d=max(i+j for _,_,_,_,i,j in f.to_dict())
        base={}
        for (_,_,i,j,k,l),c in f.to_dict().items():
            p=base.setdefault((k,l),Poly([]))
            h,m=(i,j) if axis==0 else (j,i)
            p[m] += c*a**h
        for h,m in mons(9-d):
            rows.append([base.get((i-h,j-m),Poly([])) for i,j in mons(9)])
    assert len(rows)==55
    return rows


def primitive(f):
    return exact(f,f.content())


if __name__=='__main__':
    polys=list(tests())
    recorded=json.loads((data/'slices137.json').read_text('ascii'))
    recorded.append(json.loads((data/'horizontal138.json').read_text('ascii')))
    s=Poly([0,1])
    B=W(s)**4*s**5*(s*s+1)*(2*s-1)
    assert B.degree()==52 and B(2)*B(3)
    F=[]
    for (axis,a),coeff,d in zip([(0,2),(0,3),(1,2)],recorded,[382,382,380],strict=True):
        f=interpolate(specialized(polys,axis,a))
        assert f.degree()==d and coeff==list(map(int,f.coeffs()))
        F.append(f)
        print('uv'[axis],'fixed at',a,'degree',d,'coefficients',d+1,flush=True)
    assert primitive(F[0].gcd(F[1]))==B
    C=B*(s-2)*(s*s-2)*(3*s-4)
    assert primitive(F[0].gcd(F[2]))==C
    q,r=exact(F[0],C),exact(F[2],C)
    assert q.degree()==326 and r.degree()==324 and primitive(q.gcd(r))==1
    print('Primitive gcd degrees 52 and 56. Reduced degrees 326 and 324. Coprime.')
