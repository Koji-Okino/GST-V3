"""The first surviving weight at M=2p. All indices are zero-based."""
from runpy import run_path
from pathlib import Path
import json
from math import gcd, prod
b = run_path(str(Path(__file__).with_name("bands212.py").resolve()))
N,y,ctx,one,tests,scols,row,modular,piv,simpledet,specialize,linear_roots,fmpz_mat = (
    b[z] for z in "N y ctx one tests scols row modular piv simpledet specialize linear_roots fmpz_mat".split())

def allowed(n,h):
    m=2*n-2
    return gcd(m,h)==1 and (n-2)*h-2*m>max(m,h)

def root_test(f,n,h):
    if n is not None:
        for c in linear_roots(f,1):
            if c<=0: continue
            r=(2*n-2)/c
            assert r.denominator!=1 or r<13 or not allowed(n,int(r)),(n,r,f)
        return
    if h is not None:
        for k in linear_roots(f,0):
            assert k.denominator!=1 or k<8 or not allowed(int(k),h),(h,k,f)
        return
    i,j=map(int,f.degrees())
    if j==0:
        assert all(k.denominator!=1 or k<8 for k in linear_roots(f,0))
        return
    top=[(int(a),int(t)) for (a,d),t in f.to_dict().items() if d==j]
    assert len(top)==1 and top[0][0]==0
    lead=abs(top[0][1])
    hs=[a for a in range(13,lead+1,2) if lead%a==0]
    if hs: print("Possible heights",i,j,lead,*hs)
    for r in hs:
        z=specialize(f,None,r,2,j)
        assert z
        root_test(z,None,r)

def check():
    assert all(10009%i for i in range(2,101))
    ts=tests(8,12)
    assert all(tuple(sorted(a)) == a for _, _, _, a, _ in ts)
    order = [(2*d + sum(a), d, a, v) for _, _, d, a, v in ts]
    assert order == sorted(set(order))
    cc=scols(9,12)
    A=[row(t,cc,8) for t in ts]
    encoded=json.loads(Path(__file__).with_name("relation213.json").read_text())
    V=[ctx.from_dict({(i,j):v for i,j,v in poly}) for poly in encoded]
    assert len(ts)==len(V)==102 and len(cc)==170
    assert [bool(v) for v in V]==[max(t[3],default=0)<=4 for t in ts]
    assert max(v.total_degree() for v in V)==16
    expected=prod((y-r)*(y+r) for r in range(1,5)) * prod(N-j*y-r for j in (3,4) for r in (1,2))
    assert ts[-1]==(0,0,4,(),0) and V[-1]==expected
    def dot(I,j):
        return sum((V[i]*A[i][j] for i in I),one*0)
    assert all(not dot(range(102),j) for j in range(170))
    print("Polynomial relation 102 x 170, degree 16, support 90, all columns zero")
    # At height 7 every omitted term already has a vanishing coefficient.
    assert all(not specialize(V[i],None,7,2,16)
               for i,z in enumerate(ts) if max(z[3],default=0)>3)
    for n in range(4,8):
        gone=[i for i,(_,_,d,a,v) in enumerate(ts) if d+len(a)>n]
        assert all(not dot(gone,j).subs({'N':n}) for j,(l,a) in enumerate(cc) if len(a)<=n+l)
        print("Omitted rows vanish in sum",n,len(gone))
    count=total=fixed=0
    for n in [None,4,5,6,7]:
        for h in [None,7,9,11]:
            if n and h and not allowed(n,h):continue
            I=[i for i,(_,_,d,a,v) in enumerate(ts)
               if d+len(a)<=(n or 8) and max(a,default=0)+4<=(h or 12)]
            J=[i for i,(l,a) in enumerate(cc) if len(a)<=(n or 8)+l and max(a,default=0)<=(h or 12)]
            B=[[A[i][j] for j in J] for i in I]
            L=modular(B,n,h,2)
            r=piv(L.transpose())
            c=piv(L)
            assert len(r)==len(c)==len(I)-1,(n,h,len(r),len(I))
            print("Case",n or "*",h or "*","size",len(I),len(J),"rank",len(r),flush=True)
            print("Global indices, rows",*(I[i] for i in r))
            print("Global indices, columns",*(J[j] for j in c))
            if n and h:
                fixed+=1
                continue
            D=16
            C=[[specialize(B[i][j],n,h,2,D) for j in c] for i in r]
            assert all(x.degrees()[1]<=D for row0 in B for x in row0)
            a,fs=simpledet(C)
            assert a
            print("det",a," ".join("("+str(f)+")^"+str(e) for f,e in fs))
            for s,t in ((31,17),(47,29)):
                assert fmpz_mat([[v(s,t) for v in q] for q in C]).det()==a*prod(
                    f(s,t)**e for f,e in fs)
            for f,e in fs: root_test(f,n,h)
            count+=1
            total+=len(fs)
    print("Top certificates, factors, fixed ranks",count,total,fixed)
if __name__=="__main__":
    check()
