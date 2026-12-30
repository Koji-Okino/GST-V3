"""Project coefficient equations and certify rank by explicit pair relations."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import gcd
import argparse
root=Path(__file__).resolve().parents[1]

from functools import cache
from math import prod,factorial
from collections import Counter
from flint import nmod_mat, fmpz
p=1000000007
assert fmpz(p).is_prime()

@cache
def num(w,l,e):
    if w<0:return 0
    if l>e:return int(w==0)
    return num(w-l,l,e)+num(w,l+1,e)

@cache
def part(w,l,e):
    if w==0:return ((),)
    return tuple((i,)+v for i in range(l,min(e,w)+1) for v in part(w-i,i,e))

@cache
def fac(t):return pow(prod(factorial(h) for h in Counter(t).values()),-1,p)

@cache
def coeff(e,m,t):
    return prod(m*pow(e,-1,p)-j for j in range(len(t)))*fac(t)%p

def run(e,m,q,l):
    w=q+5
    rows=part(w,l,e);idx={t:k for k,t in enumerate(rows)}
    C=[(m,v) for h in range(1,e) for v in part(w-m-h,l,e)]
    C+= [(q,v) for j in range(4,-1,-1) for v in part(j,l,e)]
    M=nmod_mat(len(C),len(idx),p)
    for i,(u,v) in enumerate(C):
        for t in part(w-sum(v),l,e):
            M[i,idx[tuple(sorted(v+t))]]=coeff(e,u,t)
    r=M.rank()
    return len(C),len(rows),r


def second(e,m,q,l):
    w=q+5
    C=[(m,v) for h in range(1,e) for v in part(w-m-h,l,e)]
    ids={v:i for i,(u,v) in enumerate(C)}
    J=[(a,b,v) for a in range(1,e) for b in range(1,a) for v in part(w-2*m-a-b,l,e)]
    if J:
        N=nmod_mat(len(J),len(C),p)
        for row,(a,b,v) in enumerate(J):
            for h,s in [(a,1),(b,-1)]:
                for t in part(m+h,l,e):
                    N[row,ids[tuple(sorted(v+t))]]=s*coeff(e,m,t)%p
        rk=N.rank()
    else:rk=0
    A,B,R=run(e,m,q,l)
    return A,B,R,A-rk-R

def pure(n,H,M,p):
    divisor=M-p-1
    return H>=n+2*((p+divisor-1)//divisor)

def bounds(n,e,i,j):
    b=min(i,j);a=(i+j)*(i+j+1)
    cap=n+2*i+j*(2*i+1)*(i+1)+(j*(j-1)//2)*((i+1)**2+(i%2==0))
    ns=[cap]
    if e>=j+2*i+max(n-j,0):ns.append(n+a+j*(j+1))
    if e>=j+4*i+max(n-j,0):ns.append(n+a+i*(i+1))
    if e>=n+a+b*(b+1):ns.append(e)
    return min(ns)

def tests():
    for e in range(6,40):
        for i in range(23):
            for j in range(e-2):
                k=(i+1)*(j+1)
                if not 5<=k<=23:continue
                if e>=24 and i+j>=6:continue
                b=24 if j>=6 else bounds(4,e,i,j) if i*j else max(2*i+1,4+2*j)
                for m in range(e+1,b):
                    q=(e-j-1)*m-(i+1)*e
                    if gcd(e,m)>1 or q<=m:continue
                    if not j and pure(4,e,m,i) or not i and pure(4,m,e,j):continue
                    yield e,m,q,i,j


def get(rows):
    # Use the rank of the explicit pair relations to bound the kernel from below.
    # The surviving multiples of the q coefficients include C5 itself.
    out=['e\tm\tq\ti\tj\tfirst_x\tcolumns\trows\trank\tpair_rank']
    rest=['e\tm\tq\ti\tj\tk']
    for e,m,q,i,j in rows:
        if q<=85 or not i*j:
            ok=False
            w=q+5
            for l in range(e if i*j else 5,1,-1):
                c=sum(num(w-m-h,l,e) for h in range(1,e))+sum(num(jj,l,e) for jj in range(5))
                if c>(210 if i*j else 3000):break
                b=num(w,l,e)
                if i*j and b>4000:break
                if c>b+sum(num(w-2*m-a-g,l,e) for a in range(1,e) for g in range(1,a)):continue
                a,b,r,d=second(e,m,q,l)
                assert d>=0 and a==c
                if d==0:
                    ok=True
                    out.append('\t'.join(map(str,(e,m,q,i,j,l,a,b,r,a-r))))
                    break
            if ok:continue
        assert i*j
        rest.append('\t'.join(map(str,(e,m,q,i,j,(i+1)*(j+1)))))
    return out,rest


def emit(name,data,folder):
    raw=('\n'.join(data)+'\n').encode('ascii')
    if folder:
        folder.mkdir(parents=True,exist_ok=True)
        (folder/name).write_bytes(raw)
    else:
        assert (root/'results'/name).read_bytes()==raw
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path)
    dest=parser.parse_args().out
    rows=list(tests())
    assert len(set(rows))==len(rows)==18688
    assert sum(i*j==0 for e,m,q,i,j in rows)==234
    out,rest=get(rows)
    assert len(out)+len(rest)==len(rows)+2
    print('After general tests',len(rows),'pure 234 mixed 18454')
    print('Projected full rank modulo pair relations',len(out)-1,'pure 234 mixed',len(out)-235)
    print('Before overlap, mixed triples',len(rest)-1)
    for k in (0,1,2):
        print('maximum','emq'[k],max(int(x.split()[k]) for x in rest[1:]))
    print('nonzero pair rank',sum(int(a.split()[-1])>0 for a in out[1:]))
    emit('projection189.tsv',out,dest)
    emit('screen189.tsv',rest,dest)
