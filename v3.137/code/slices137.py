"""Another prime, direct evaluation, and two reductions."""
import limit
import json
from pathlib import Path
from flint import nmod_poly, nmod_mat, fmpz
from endpoint137 import tests, mons, W

P=1000033
assert fmpz(P).is_prime()
def fixed_polys(a):
    # Direct grouping over F_P, including row extension by shifting column keys.
    mat=[]
    for name,F in tests():
        D={}
        for (_,_,i,j,k,l),c in F.terms():
            k,l,j,i=map(int,(k,l,j,i))
            dst=D.setdefault((k,l),[0]*(F.degrees()[3]+1))
            dst[j]=(dst[j]+int(c)*pow(a,i,P))%P
        d=max(i+j for i,j in D)
        for k,l in mons(9-d):
            mat.append([nmod_poly(D.get((i-k,j-l),[]),P) for i,j in mons(9)])
    return mat

def main():
    path=Path(__file__).resolve().parents[1]/'data/slices137.json'
    f,g=(nmod_poly(a,P) for a in json.loads(path.read_text()))
    for a,h in ((2,f),(3,g)):
        mat=fixed_polys(a)
        for b in range(300,717):
            assert nmod_mat([[int(q(b)) for q in r] for r in mat],P).det()==h(b)
        print('u',a,'mod',P,'checked 417 slice values, degree',h.degree())
    z=nmod_poly([0,1],P)
    d=W(z)**4*z**5*(z*z+1)*(2*z-1)
    assert f.gcd(g)*d.leading_coefficient()==d
    print('Slice gcd degree',d.degree())
    mat=fixed_polys(2)
    rows=[i for i in range(55) if i not in (46,47,50)]
    cols=[i for i,(j,k) in enumerate(mons(9)) if k<=7]
    h=nmod_mat([[int(mat[i][j]((P+1)//2)) for j in cols] for i in rows],P)
    assert h.rank()==52
    print('Exceptional minor at (2,1/2)',int(h.det()),'rank 52')
if __name__=='__main__':
    main()
