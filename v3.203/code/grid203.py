"""Verify the signed polynomials from raw moments and integer matrices.
The grid is triangular in the parameters. These are interpolation points,
not degree-pair samples. The row choices and targets are shared.
"""
from pathlib import Path
from runpy import run_path
from math import comb,prod
from functools import cache
lib=run_path(str(Path(__file__).resolve().with_name("minors203.py")))
from flint import fmpz_mat, fmpz_poly
goal,ROWS=lib["goal"],lib["ROWS"]


def partitions(n,m=None):
    if not n:
        yield ()
        return
    for h in range(min(n,m or n),1,-1):
        for rest in partitions(n-h,h):
            yield rest+(h,)


COLUMNS={8:[0,2,3,4,5,8],9:[0,2,3,4,5,6,9],10:[0,2,3,4,5,6,7,10],
         11:[0,2,3,4,5,6,7,8,11],12:[0,2,3,4,5,6,7,8,9,12]}


def main():
    u = fmpz_poly([0,1])
    uu = [u**j for j in range(13)]
    def centered(A,B):
        X = A*u+B
        xp = [X**j for j in range(13)]
        p = [uu[0]]
        for j in range(1,13):
            p.append(A*uu[j]+B-sum(comb(j,h)*xp[j-h]*p[h] for h in range(j)))
        return p
    @cache
    def equal(A):
        return centered(A,A)
    def numbers(k,ps,p):
        rows = [[] for _ in ps]
        cc_pure = range(4,k//2+1)
        for moments,cc in zip(p,[COLUMNS[k],cc_pure]+([cc_pure] if k>=10 else [])):
            for out,pp in zip(rows,ps):
                poly = prod(moments[h] for h in pp)
                out.extend(poly[h] for h in cc)
        return fmpz_mat(rows)
    bound = {k:k*len(r) for k,r in ROWS.items()}
    tests = {k:[sorted(partitions(k))[l] for l in ROWS[k]] for k in ROWS}
    counts = dict.fromkeys(ROWS,0)
    for level in range(max(bound.values())+1):
        for a in range(level+1):
            b = level-a
            p = (centered(a,b),equal(a),equal(b))
            for k in ROWS:
                if level<=bound[k]:
                    assert numbers(k,tests[k],p).det()==goal(k,a,b),(a,b,k)
                    counts[k] += 1
    assert counts == {k:comb(v+2,2) for k,v in bound.items()}
    print("Triangular grids",*counts.values(),"total",sum(counts.values()),flush=True)
    for M,H in [(7,8),(8,7)]:
        N=M*H
        p=[]
        for A,B in [(M,H),(M,M),(H,H)]:
            X=A*u+B
            p.append([A*(N*u-X)**j+B*(N-X)**j+(N-A-B)*(-X)**j for j in range(13)])
        mat=numbers(12,sorted(partitions(12)),p)
        assert mat.rank()==16 and numbers(12,tests[12],p).det()==0
        for h in range(16,21):
            ix=[*range(15),h]
            det=fmpz_mat([[mat[i,j] for j in range(16)] for i in ix]).det()
            if det%1000003:
                print("Exceptional degrees",M,H,"full rank",mat.rank(),"last row",h,"residue",int(det%1000003))
                break
        else:
            raise AssertionError("change exceptional row set")


if __name__=="__main__":
    main()
