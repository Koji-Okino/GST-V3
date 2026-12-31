"""Check the target rows by transposed rational RREF with reversed reductions."""
import unit145 as U
from flint import fmpq_mat,fmpq
def bycolumns(g,k,rows,target,N=13):
    a,b=g.degrees()[0],k.degrees()[1]
    g,k=U.lift(g),U.lift(k)
    x,y,z=U.ctxq.gens()[:3]
    def block(p):return (p%k)%g
    def vec(p):
        dd=p.to_dict()
        assert all(i<a and j<b and t<=N and l==m==0 for (i,j,t,l,m) in dd)
        return [dd.get((i,j,t,0,0),0) for i in range(a) for j in range(b) for t in range(N+1)]
    target=block(U.lift(target))
    mat=[]
    for p in rows:
        p=U.lift(p)
        for i in range(a):
            for j in range(b):
                h=block(p*x**i*y**j)
                if not h:continue
                for t in range(N-h.degrees()[2]+1):
                    mat.append(vec(h*z**t))
    A=fmpq_mat(mat+[vec(target)]).transpose()
    B,rank=A.rref()
    assert len(mat)>0
    for i in range(rank):
        assert any(B[i,j] for j in range(B.ncols()-1))
    print("Rational RREF", str(g), str(k), rank, flush=True)
    return rank
U.span=bycolumns
U.main(True)
