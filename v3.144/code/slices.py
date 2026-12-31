"""Second interpolation. Fix t instead of s and use W_*+(a+bt)G."""
from net import net, marks, s, t, p, univar, coordinates, nmod_mat, quadratic
from pathlib import Path
import json

def simple(f,x,y):
    a,b,c=quadratic(f,x,y)
    return (b*b-4*a*c)%p != 0

W,G,line=net()
P=2*W[0]+3*W[1]+W[2]
A=P.derivative('s')*G-P*G.derivative('s')
B=P.derivative('t')*G-P*G.derivative('t')
data=json.loads((Path(__file__).resolve().parents[1]/'data'/'residual.json').read_text())
mon=[(i,j) for i in range(22) for j in range(22-i)]
assert mon==[tuple(z) for z in data['monomials']]
rows=[]
known={tuple(q[2:]) for q in data['points']}
new=set()
for y in range(500,900):
    if y in {b for a,b in marks}: continue
    poly=univar(A.subs({'t':y}).compose(t,s))
    if not poly: continue
    for x,e in poly.roots():
        x=int(x)
        if e!=1 or not G(x,y): continue
        iv=pow(int(G(x,y)),-1,p)
        b=-int(B(x,y))*iv*iv%p
        a=(-int(P(x,y))*iv-b*y)%p
        F=P+(t*b+a)*G
        i,j,k=coordinates(F)
        if not k or not simple(F,x,y) or not all(simple(F,*q) for q in marks): continue
        u,v=i*pow(k,-1,p)%p,j*pow(k,-1,p)%p
        assert (u+line[1]*v+line[2])%p
        if (u,v) in known or (u,v) in new: continue
        new.add((u,v))
        rows.append([pow(u,i,p)*pow(v,j,p)%p for i,j in mon])
M=nmod_mat(rows,p)
assert M.rank()==252 and len(rows)==len(new)
assert not any((M*nmod_mat([[c] for c in data['coefficients']],p)).entries())
print('Complementary slices from t=500 through 899.')
print(len(rows),'distinct new parameters, rank 252, same normalized kernel.')
