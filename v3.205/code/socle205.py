"""Alternate test of pair205.log via the top Laurent coefficient, no use of (45).
The residue for a centered monomial a of degree i times T^{s-i} is the socle
coordinate of a [z^{F-i}](1+sum x_j z^j)^{v/e} in the two-generator quotient.
Only mod-65537 ranks are computed. A match gives a lower-bound certificate
when combined with the stated characteristic-zero bounds.
"""
from pathlib import Path
from runpy import run_path
import sys,os
# All NumPy arrays use signed 64-bit integers. The bounds below make
# each unreduced matrix product smaller in absolute value than 2^49.
BASE=Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))
os.environ["OPENBLAS_NUM_THREADS"]="1"
from math import comb,isqrt
from flint import nmod_mat
import numpy as np
P=65537
assert all(P%j for j in range(2,1+isqrt(P)))
def to_mat(A):
    return nmod_mat(A.tolist(),P)

def table(e,d):
    F=(e-1)*(d-1)
    # A is a complete intersection of this known Hilbert series.
    dims=[1]+[0]*F
    for j in range(2,e+1):
        for i in range(j,F+1):dims[i]+=dims[i-j]
        for i in reversed(range(d+j-1,F+1)):dims[i]-=dims[i-d-j+1]
    rng=np.random.default_rng(123)
    # Each exponent fits in a 7-bit slot. Use a fixed seed for choosing
    # combinations of valid relations. The rank is always verified.
    assert F<100 and e<16 and d<40 and max(dims)<1000
    powers=[0,0]+[1<<(7*j) for j in range(e-2,-1,-1)]
    labels=[[0]]
    T={}
    cf=[np.array([1],dtype=np.int64)]
    split=[{}]
    for w in range(1,F+1):
        J=range(2,min(w,e)+1)
        ls=sorted({powers[j]+v for j in J for v in labels[w-j]}, reverse=True)
        n=len(ls)
        assert n<16000
        ix={a:l for l,a in enumerate(ls)}
        cols={j:[ix[v+powers[j]] for v in labels[w-j]] for j in J}
        # Consecutive factors a_i,a_j in either order give the same
        # monomial. Add the commutation constraints on the quotient.
        rows=[]
        for j in J:
            for i in range(2,min(j-1,w-j)+1):
                if not labels[w-i-j]:continue
                A=T[w-i,j]
                C=T[w-j,i]
                ok=np.logical_or(A.max(axis=1)>1,C.max(axis=1)>1)
                ok|=(A.sum(axis=1)!=1)|(C.sum(axis=1)!=1)
                ok|=np.array(cols[i])[A.argmax(axis=1)]!=np.array(cols[j])[C.argmax(axis=1)]
                if not ok.any():continue
                Z=np.zeros((ok.sum(),n),dtype=np.int64)
                Z[:,cols[i]]=A[ok]
                Z[:,cols[j]]-=C[ok]
                rows.append(Z)
        # Impose the degree-d Laurent conditions by (42).
        if w<e+d:
            f=np.zeros(n,dtype=np.int64)
            for j in J:
                if w-j<=d:f[cols[j]]+=((e+d)*j-e*w)*cf[w-j]
            f=f%P
            if w>d:rows.append(f[None,:])
        piv=[]
        if rows:
            mat=np.vstack(rows)
            rank=n-dims[w]
            # Mix and fold long rows. The original relation rank over Q
            # is at most n-dims[w] by (24), while any modular minor is
            # a lower bound. Matching ranks determine the reductions.
            if mat.shape[0]>rank+4:
                assert mat.shape[0]<30000
                projection=np.zeros((rank+4,n),dtype=np.int64)
                for repeat in range(4):
                    perm=rng.permutation(len(mat))
                    for j in range(0,len(mat),rank+4):
                        selected=perm[j:j+rank+4]
                        projection[:len(selected)]+=mat[selected]*rng.integers(1,P,(len(selected),1))
                RR,r=to_mat(projection%P).rref()
            else:
                r=-1
            if r!=rank:
                RR,r=to_mat(mat%P).rref()
            assert r==rank
            RR=np.array(RR.tolist(),dtype='int64')[:r]
            piv=(RR!=0).argmax(axis=1).tolist()
        free=sorted(set(range(n))-set(piv))
        V=np.zeros((n,len(free)),dtype=np.int64)
        V[free]=np.eye(len(free),dtype=np.int64)
        if piv:V[piv]=(-RR[:,free])%P
        labels.append([ls[k] for k in free])
        split.append({})
        which={v:i for i,v in enumerate(free)}
        for j in J:
            T[w,j]=V[cols[j]]
            for i,c in enumerate(cols[j]):
                if c in which:split[w][which[c]]=j,i
        assert len(split[w])==len(free)
        if w<=d:cf.append((f@V%P*pow(w*e,-1,P))%P)
    A=list(map(len,labels))
    assert A==dims and max(A)<1000 and A==A[::-1] and sum(A)==comb(e+d,e)//(e+d)
    return A,split,T

def check(M,H,p,q,log):
    e,d=sorted([M,H])
    F=(e-1)*(d-1); S=M+p*H
    A,split,T=table(e,d)
    # Y[i] pairs complementary weights of the two-generator quotient.
    Y=[np.ones((1,1),dtype=np.int64)]
    for i in range(1,S+1):
        r=np.empty((A[i],A[F-i]),dtype=np.int64)
        for k,(j,a) in split[i].items():
            r[k]=(T[F-i+j,j]@Y[i-j][a])%P
        Y.append(r)
    def gram(v):
        n=F-v-1
        cf=[np.ones(1,dtype=np.int64)]
        for u in range(1,F+1):
            z=np.zeros(A[u],dtype=np.int64)
            for j in range(2,min(u,e)+1):
                z+=((e+v)*j-e*u)*(cf[u-j]@T[u,j]%P)
            cf.append((z%P*pow(e*u,-1,P))%P)
        # Q[i,j] is the residue on two coefficient monomials of weights
        # i,j, padded by the appropriate T powers. Compute the rows by
        # moving one factor from the left argument to the right.
        Q={}
        for w in range(n+1):
            Q[0,w]=(Y[w]@cf[F-w])[None,:]%P
            for i in range(1,w+1):
                j=w-i
                if i>j:
                    Q[i,j]=Q[j,i].T
                    continue
                B=np.empty((A[i],A[j]),dtype=np.int64)
                for k,(t,a) in split[i].items():
                    B[k]=(T[j+t,t]@Q[i-t,j+t][a])%P
                Q[i,j]=B
        return Q
    cov={h:gram(q+h) for h in [0,M,H]}
    def matrix(h,U,V):
        out=np.zeros((len(U),len(V)),dtype=np.int64)
        def blocks(L):
            tmp={}
            for k,(i,a) in enumerate(L):tmp.setdefault(i,[]).append((k,a))
            return {i:tuple(np.array(ll).T) for i,ll in tmp.items()}
        I=blocks(U); J=blocks(V)
        for i,(xp,xa) in I.items():
            for j,(yp,ya) in J.items():
                out[xp[:,None],yp]=cov[h][i,j][xa[:,None],ya]
        return out
    # Select nondegenerate subsets and compare their sizes with (17).
    B=[]
    for k in range(1+S//2):
        U=(B[-1] if k else [])+[(k,a) for a in range(A[k])]
        R,r=to_mat(matrix(0,U,U)).rref()
        inds=(np.array(R.tolist())[:r]!=0).argmax(axis=1)
        V=[U[i] for i in inds]
        assert to_mat(matrix(0,V,V)).rank()==r
        B.append(V)
    B.extend(B[S-k] for k in range(len(B),S+1))
    assert list(map(len,B))==log['B']
    E=[];G=[]
    for k in range(S+1):
        G.append(to_mat(matrix(0,[(k,a) for a in range(A[k])],B[S-k])).rank() if A[k] else 0)
        blocks=[matrix(h,B[k],B[S-k-h]) for h in [M,H] if S-k>=h]
        E.append(to_mat(np.hstack(blocks)).rank() if blocks else 0)
    assert E==log['E'],(E,log['E'])
    assert G==log['G'],(G,log['G'])
    assert [len(B[k+1])-G[k+1]-E[k] for k in range(S)]==log['Q1']
    assert [(x-G[k] if k<=S else x) for k,x in enumerate(A)][::-1]==log['C']
    return S+1,F+1
if __name__=='__main__':
    cases={}
    for line in (Path(sys.argv[1]) if len(sys.argv)>1 else BASE/'results/pair205.log').read_text(encoding='utf8').splitlines():
        if line.startswith("M H "):
            k=tuple(map(int,line.split()[11:15]))
            cases[k]={}
        elif line.split()[0] in ['B','E','G','C','Q1']:
            cases[k][line.split()[0]]=list(map(int,line.split()[1:]))
    ss=ff=0
    assert len(cases)==50
    for i,(k,v) in enumerate(cases.items(),1):
        s,f=check(*k,v)
        ss+=s;ff+=f
        print(i,k,"PASS B E G Q1 C",flush=True)
    assert (ss,ff)==(1814,3150)
    print("Passed triples, B/E/G, Q1 and C:",len(cases),ss,ss-len(cases),ff)
