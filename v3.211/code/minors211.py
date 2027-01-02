"""Normalized continued moments in Z[N,y], where N=s and y=c."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from itertools import product
from functools import cache
from math import prod
from flint import fmpz_mpoly_ctx

C = fmpz_mpoly_ctx.get(['N','y'])
N,y = C.gens()
one = 0*N+1
# Left part | right parts.
BLOCKS = dict(D=('33','222'), U=('5','23'), V=('6','33'), W=('6','24'), X=('7','25'))
# Remaining factors multiply (d2)_(N-a), a the length of this word.
COLS = ('','3','33','4','333','34','5')
# t, minimum H, u, selected column numbers, test words.
# The H=5 entries with t>=2 use only this exact height.
DATA = (
    (0,5,0,'0','-'),
    (0,5,1,'0','U'),
    (1,5,2,'01','2 UU'),
    (2,5,2,'012','2 UU D'),
    (2,6,2,'0123','2 UU V W'),
    (2,5,3,'012','3 2U UUU'),
    (2,7,3,'0123','3 2U UUU UW'),
    (3,5,3,'0124','3 2U UUU UD'),
    (3,6,3,'01234','3 2U UUU UD UV'),
    (3,7,3,'012345','X UV UW UUU 2U 3'),
    (3,5,4,'01246','22 3U 2UU UUUU 2D'),
    (3,7,4,'0123456','2W 22 UX 2V 3U 2UU VV'),
)

def fall(x,n):
    assert n>=0
    return prod((x-i for i in range(n)),start=one)

@cache
def row(word,H,h):
    fixed = ''.join(z for z in word if z.isdigit())
    extra = [BLOCKS[z] for z in word if z.isalpha()]
    L = len(extra)
    assert L<=4
    assert all(int(d)<=H for d in fixed+''.join(a+b for a,b in extra))
    assert sum(map(int,fixed))+sum(sum(map(int,a))-4 for a,b in extra)==h
    j = y-len(fixed)-word.count('D')
    ans = [0*one for _ in COLS]
    for bits in product((0,1),repeat=L):
        l = sum(bits)
        w = fall(j,l)*fall(N-j,L-l)
        parts = fixed+''.join(pair[b] for pair,b in zip(extra,bits))
        m = 2*(len(fixed)+word.count('D')+l)-parts.count('2')
        assert 0<=m<=h
        d3 = parts.count('3')
        d4 = parts.count('4')+N-L-j+l
        d5 = parts.count('5')
        for i,col in enumerate(COLS):
            a = len(col)
            f = fall(d3,col.count('3'))*fall(d4,col.count('4'))*fall(d5,col.count('5'))
            if f:
                ans[i] += w*f*fall(2*y-m,h-m)*fall(2*y-N+1,m-a+1)
    return ans

def det(A):
    """Fraction-free elimination over Z[N,y] with checked exact divisions."""
    den = one
    sign = 1
    while len(A)>1:
        i = next(i for i,r in enumerate(A) if r[0])
        if i:
            A[0],A[i] = A[i],A[0]
            sign = -sign
        first = A[0]
        B = []
        for r in A[1:]:
            t = []
            for a,b in zip(r[1:],first[1:]):
                q,rem = divmod(a*first[0]-b*r[0],den)
                assert not rem
                t.append(q)
            B.append(t)
        den = first[0]
        A = B
    return sign*A[0][0]

def subsets(A):
    # Independent expansion by the last row, retaining all column subsets.
    from itertools import combinations
    D = {(): one}
    for r, values in enumerate(A,1):
        D = {J: sum((-1)**(r-1-i)*values[j]*D[J[:i]+J[i+1:]]
                    for i,j in enumerate(J))
             for J in combinations(range(len(A)),r)}
    return D[tuple(range(len(A)))]

def check():
    for t,H,u,cols,words in DATA:
        keys = words.split()
        n = len(keys)
        A = [[row(key,H,u)[i] for i in map(int,cols)] for key in keys]
        assert all(len(r)==n for r in A)
        R = det(A.copy())
        assert R and R==subsets(A)
        k,F = R.factor()
        assert k and R==k*prod(f**e for f,e in F)
        print(t,H,u,n,k,*('('+str(f)+')^'+str(e) for f,e in sorted(F,key=lambda z:str(z[0]))))
        for f,e in F:
            assert f.total_degree()==1
            b = int(f(0,0))
            a,j = int(f(1,0))-b,int(f(0,1))-b
            if 0<abs(j)<H: continue
            if j==0 and a and (a*(4 if t==3 and H==5 and u==4 else 3)+b)*a>0: continue
            raise AssertionError((t,H,u,f))
    print("Two determinant expansions and exact factor checks",len(DATA))

if __name__=='__main__':
    check()
