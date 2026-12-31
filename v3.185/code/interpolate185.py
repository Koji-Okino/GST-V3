"""Check the final elimination independently from a fixed projectivity matrix.
Use ordinary QQ[x] remainders and interpolate at integer t and h.
The same mathematical divisibility condition is assumed in paired185.py.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from itertools import combinations
from flint import fmpq_poly, fmpz_mat, fmpz_poly as P
from math import factorial

t = P([0,1])
k0=(t-3)*(t+3)*(493*t**6+864*t**5-621*t**4-12240*t**3-23445*t**2+5616*t+10773)
k1=(t-3)**2*(t*t+15)*(29*t*t-15)*(17*t*t+72*t+87)
k2=-(t+3)**2*(29*t*t-15)*(17*t**4-16*t**3-54*t**2+72*t+189)
k3=-(t-3)*(t+3)*(493*t**6+760*t**5-933*t**4-6000*t**3-4725*t**2+3384*t+4077)

def phi(v):
    return 289*v**4+688*v**3+492*v**2-192*v-189

assert k0*k3-k1*k2 == 36*(t-3)**2*(t+3)**4*phi(t)*phi(-t)
triples = list(combinations(range(4),3))
indices = [(i,j) for i in triples for j in triples][:5]

def values(a):
    k=(a-3)*(a*a+15)
    d=-(a+3)**3
    x=fmpq_poly([0,1])
    c=k*x**2-(d+(a*a-9)*(a-3))*x+d
    p,q=(x*k0(a)+k2(a)),(x*k1(a)+k3(a))
    def evaluate(h,i):
        f=(c+2*d*(x-1))*(p**(3-i))*(q**i)-2*h*d*x**(4-i)
        r=(f%(c**2))*k**4
        assert r.denom()==1
        return [r[j].numerator for j in range(4)]
    rows=[]
    for h in range(4):
        m=[evaluate(h,i) for i in range(4)]
        rows.append([fmpz_mat([[m[i][j] for j in J] for i in I]).det() for I,J in indices])
    # Evaluation at 0,1,2,3 multiplies a coefficient determinant by 12.
    out=[]
    for last in (3,4):
        v=fmpz_mat([r[:3]+[r[last]] for r in rows]).det()
        assert v%12==0
        out.append(v//12)
    return out

def interpolate(seq):
    z=P([])
    prod=P([1])
    for j in range(len(seq)):
        d=factorial(j)
        assert seq[0]%d==0
        z+=prod*(seq[0]//d)
        prod*=t-(j+4)
        seq=[b-a for a,b in zip(seq,seq[1:])]
    return z

if __name__=='__main__':
    # deg k,C <=3, deg K <=8, two pseudo-division steps each add at most 6.
    bound=4*3*(3+3*8+2*6)
    data=[values(j) for j in range(4,5+bound)]
    f,g=map(interpolate,zip(*data))
    G=(t-3)**54*(t+3)**79*(t*t+15)**40*(phi(t)*phi(-t))**4
    assert (f.degree(),g.degree())==(310,311)
    assert f.gcd(g)==126806761930752*G
    assert [(f(i),g(i)) for i in range(4,5+bound)]==[tuple(r) for r in data]
    print("Degree bound",bound,"integer nodes",len(data),"h values per node",4)
    print("Reconstructed degrees",f.degree(),g.degree(),"and gcd",G.degree())

