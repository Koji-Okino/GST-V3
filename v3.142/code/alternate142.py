"""Reconstruct the second determinant by interpolation, using all its rows."""
import limit
import json, argparse
from pathlib import Path
from operator import itemgetter
from concurrent.futures import ProcessPoolExecutor
from flint import nmod_poly, nmod_mat
from endpoint137 import z,v,X,Y,W,tests,mons,ring,shifted_degree,penalty

P=998244353
T=nmod_poly([0,1],P)
COL=mons(9)
divisor=W(T)**4
DATA=Path(__file__).resolve().parents[1]/'data'/'K142.json'

def extra():
    u=z
    x,p=4+(2*u-1)*X,2*u+1+(1+u*u)*X
    y,q=4+(2*v-1)*Y,2*v+1+(1+v*v)*Y
    A=(u*u-1)*p*p+2*u*(1-u)*x*p-x*x
    B=(v*v-1)*q*q+2*v*(1-v)*y*q-y*y
    G=-((2*x-p)*A+5*x*x)
    J=(2*y-q)*B+5*y*y
    H=A+B+2*((u*u+v*v)*x*y+p*y+q*x-(u+v)*p*q)
    return A*J*J+B*G*G-(A+B+H)*G*J

def setup():
    global polys
    polys=[]
    for name,f in tests():
        if name=='theta2':
            f=extra()
            assert max(sum(e[4:]) for e in f.to_dict())==8
            multiples=[(0,0)]
        else:
            multiples=mons(9-max(sum(e[4:]) for e in f.to_dict()))
        polys.append((name,f,multiples))
    assert len(polys)==26 and polys[2][0]=='theta2'
    assert sum(len(m) for _,_,m in polys)==55

def bounds():
    sums=[0,0]
    for _,f,ms in polys:
        for j,s in enumerate((z,v)):
            exps=shifted_degree(f,2+j)
            sums[j]+=sum(max(t-3*b[j]+penalty(i+b[j]) for t,i in exps) for b in ms)
            for b in ms:
                for e in (8,9):
                    part=ring.from_dict({a:c for a,c in f.to_dict().items() if a[j+4]+b[j]==e})
                    assert not part%W(s)**(e-7)
    assert sums==[-63,-63] and divisor.degree()==44
    assert sum(3*i-penalty(i) for i,j in COL)==479
    print('55 rows. Shifted sums -63 -63. Degree bounds 416 416 before division and 372 372 after.')

def sample(k):
    entries=[T*0]
    slots=[]
    for name,f,ms in polys:
        positions={}
        for e,c in f.subs({'u':k}).terms():
            assert not any(e[:3])
            ij=tuple(e[4:])
            if ij not in positions:
                positions[ij]=len(entries)
                entries.append(nmod_poly([],P))
            entries[positions[ij]][e[3]]=int(c%P)
        for a,b in ms:
            slots.extend(positions.get((i-a,j-b),0) for i,j in COL)
    assert len(slots)==55*55
    gather=itemgetter(*slots)
    g,f=T**0,T*0
    for j in range(500,918):
        d=nmod_mat(55,55,gather([q(j) for q in entries]),P).det()
        q=(d-f(j))/g(j)
        if j==917:
            assert not q
        f+=int(q)*g
        g*=T-j
    assert divisor(k)
    h,r=divmod(f,divisor*int(divisor(k)))
    assert not r and h.degree()<=372
    return [int(h[i]) for i in range(373)]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,choices=range(1,5),default=3)
    jobs=parser.parse_args().jobs
    setup()
    bounds()
    keys=range(2,377)
    if jobs==1:
        rows=list(map(sample,keys))
    else:
        with ProcessPoolExecutor(jobs,initializer=setup) as pool:
            rows=list(pool.map(sample,keys))
    U=nmod_mat([[pow(k,j,P) for j in range(373)] for k in keys],P)
    R=nmod_mat(json.loads(DATA.read_bytes()),P)
    assert U*R==nmod_mat(rows,P)
    out=R.tolist()
    assert max(i for i,r in enumerate(out) if any(r))==336
    assert max(j for j,r in enumerate(zip(*out)) if any(r))==337
    print('375 slices with 418 determinants each. All 139129 coefficients agree.')
    print('Affine bidegrees modulo the prime: 336 337. Projective degrees used: 372 372.')

if __name__=='__main__':
    main()
