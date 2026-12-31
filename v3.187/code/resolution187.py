"""Sample checks of (26)–(31), using rational polynomial rings and matrices."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb
from collections import Counter, defaultdict
from flint import fmpq as Q, fmpq_mat
from sympy import QQ, Poly, Rational, symbols

def test(H,M,p,W):
    N=H+M-1
    L,U=sorted((M,H+p))
    d=symbols('d1:'+str(M+1))
    # Compute (22) by binomial expansion truncated after z^N.
    coeff=[1]+[0]*N
    terms=[1]+[0]*N
    C=1
    for k in range(1,N+1):
        C*=Rational(H-(k-1)*M,M*k)
        for i in range(N,k-1,-1):
            terms[i]=sum(terms[i-j]*d[j-1] for j in range(1,min(M,i-k+1)+1))
            coeff[i]+=C*terms[i]
    b=[Poly(f,*d,domain=QQ) for f in coeff]
    for n in range(1,N+1):
        rhs=sum(((H+M)*j-M*n)*Poly(d[j-1],*d,domain=QQ)*b[n-j]
                for j in range(1,min(n,M)+1))
        assert rhs==M*n*b[n]
    unit=(0,)*M
    def add(a,b):
        return tuple(x+y for x,y in zip(a,b))
    @cache
    def parts(w,l=M):
        if w<0:return ()
        if not w:return (unit,)
        if not l:return ()
        inc=tuple(int(i==l) for i in range(1,M+1))
        return parts(w,l-1)+tuple(add(inc,x) for x in parts(w-l,l))
    @cache
    def reduce_weight(w):
        mons=parts(w)
        ind={a:i for i,a in enumerate(mons)}
        rows=[(i,a) for i in range(H+1,N+1) for a in parts(w-i)]
        mat=fmpq_mat(len(rows),len(ind))
        for r,(i,a) in enumerate(rows):
            for x,c in b[i].terms():
                mat[r,ind[add(x,a)]]=Q(int(c.p),int(c.q))
        rr,rank=mat.rref()
        piv={next(i for i in range(len(mons)) if rr[row,i]):row for row in range(rank)}
        free=[i for i in range(len(mons)) if i not in piv]
        rules={mons[j]:{mons[i]:-rr[row,i] for i in free if rr[row,i]} for j,row in piv.items()}
        for i in free:rules[mons[i]]={mons[i]:Q(1)}
        return [mons[i] for i in free],rules
    def basis(w):
        return reduce_weight(w)[0]
    def nf(a):
        w=sum(i*x for i,x in enumerate(a,1))
        return reduce_weight(w)[1][a]
    I=range(p+1,L+1)
    J=range(U+1,N+1)
    eps={i:tuple(int(t==i) for t in range(1,M+1)) for i in I}
    # Solve (30) directly by weighted coefficient comparison in S.
    A={}
    for j in J:
        rows={a:r for r,a in enumerate(parts(j))}
        cols=[(i,a) for i in I for a in parts(j-i)]+[(-k,a) for k in range(H+1,U+1) for a in parts(j-k)]
        mat=fmpq_mat(len(rows),len(cols)+1)
        for c,(i,a) in enumerate(cols+[(0,unit)]):
            if i>0:mat[rows[add(eps[i],a)],c]=1
            else:
                for mon,q in b[-i or j].terms():
                    mat[rows[add(mon,a)],c]=Q(int(q.p),int(q.q))
        rr,rnk=mat.rref()
        sol=defaultdict(dict)
        for row in range(rnk):
            pivot=next(c for c in range(len(cols)) if rr[row,c])
            i,a=cols[pivot]
            if i>0 and rr[row,len(cols)]:sol[i][a]=rr[row,len(cols)]
        A[j]=sol
    @cache
    def diff(E,T):
        out=[]
        for k,i in enumerate(E):
            out.append((E[:k]+E[k+1:],T,eps[i],(-1)**k))
        for j,num in Counter(T).items():
            S=list(T);S.remove(j)
            for i,terms in A[j].items():
                if i not in E:
                    sign=(-1)**sum(a<i for a in E)
                    for mon,scale in terms.items():
                        out.append((tuple(sorted(E+(i,))),tuple(S),mon,sign*num*scale))
        return out
    count=0;cnt=0;betti=Counter()
    shifts=defaultdict(list)
    # A basis monomial in (31) has an exterior subset E and a multiset T.
    for n in range(W+1):
        for a in range(n//2+1):
            for E in combinations(I,n-2*a):
                for T in combinations_with_replacement(J,a):
                    if sum(E)+sum(T)<=W:shifts[n].append((E,T))
        if not shifts[n]:break
    assert W>=p*H
    hilb=[1]+[0]*W
    for j in range(1,p+1):
        for i in range(j,W+1):hilb[i]+=hilb[i-j]
        for i in range(W,H+j-1,-1):hilb[i]-=hilb[i-H-j]
    for w in range(W+1):
        prev={}
        last=None
        for n in range(W+2):
            curr={(E,T,r):0 for E,T in shifts[n] for r in basis(w-sum(E)-sum(T))}
            curr={a:i for i,a in enumerate(curr)}
            if not n:
                prev=curr;continue
            # Differential from degree n to degree n-1 in weight w.
            mat=fmpq_mat(len(prev),len(curr))
            for (E,T,r),col in curr.items():
                if r==unit:betti[n]+=1
                for E2,T2,mon,scale in diff(E,T):
                    for x,c in nf(add(mon,r)).items():
                        row=prev[E2,T2,x]
                        mat[row,col]+=scale*c
            rank=mat.rank()
            if n==1:
                assert len(prev)-rank==hilb[w]
                cnt+=len(prev)-rank
            else:
                assert last*mat==fmpq_mat(last.nrows(),mat.ncols())
                assert len(prev)==rank+oldrank
                count+=1
            if not curr:break
            last=mat;prev=curr;oldrank=rank
    assert cnt==comb(H+p,p)
    print((H,M,p,W),'positive terms',sorted(betti.items()),'exactness tests',count,'length through cutoff',cnt,flush=True)
    return count

if __name__=='__main__':
    print('Total',sum(test(*c) for c in [(3,2,0,16),(2,3,0,16),(3,4,1,17),(4,3,1,17),(5,7,1,13),(7,5,2,14),(3,7,3,13)]))
