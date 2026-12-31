"""Exact verification of the valuation bound 8 nu(d_g) - 3 nu(I_0) <= 14 E.

All rows are tuples of Python integers. The optional generator uses a
numerical search. The certificate and its verification use integers only.
"""
import limit
from pathlib import Path
import json

class Row(tuple):
    def __add__(self,other): return Row(a+b for a,b in zip(self,other,strict=True))
    def __sub__(self,other): return Row(a-b for a,b in zip(self,other,strict=True))
    def __rmul__(self,c): return Row(c*a for a in self)
    def __neg__(self): return (-1)*self

size=21
(E,A,B,I,L,R,P,F,F1,I1,L1,A1,B1,Q,h,i,j,l,n,o,f)=(
    Row(int(s==k) for k in range(size)) for s in range(size))
zero=0*E

# Coordinates stand for pole orders. E is the multiplicity at infinity.
# Capitals I, L, H, J, F, N, O denote evaluations at zero.
# A=a, B=b, A1=1-a, B1=1-b. R=r, P=p, Q=Q, U=P (endpoint).
H=R+Q
N=R+I
O=B+R+L-A
J=A+F-L
H1=B1+F1-I1
N1=A1+P+I1-B1
O1=P+L1
lam=R+H-L
U=lam+I1-2*P
J1=P+U

# S_+, Z_+, W_0, V_0 at zero and one.
S=A+F-I
S1=J1+L1-I1
Z=H+I-L
Z1=B1+F1-L1
W=2*A+I-2*L
V1=2*B1+L1-2*I1
V=B+L+H-I-F
W1=A1+I1+J1-L1-F1
T=B+L+N-F  # (D_0/F)(0)
D=B+F
target=8*D-3*I-14*E

# Each row is <=0. S and Z have degree at most two.
weak=[-E]
weak += [x-E for x in (A,B,A1,B1,I,L,I1,L1,R,P,Q,U,lam,W,W1,V,V1,h,i,j,l,n,o,f)]
weak += [x-2*E for x in (H,J,F,N,O,H1,J1,F1,N1,O1,Z,S,Z1,S1,D,A1+F1)]
weak += [H+l-L-E]
# The following four valid strengthenings use S1, Z and the affine slopes.
weak += [2*S-4*E+B,2*S-4*E+B1,2*Z1-4*E+A1,2*Z1-4*E+A]

# A split is a disjunction. At least one of its rows is <=0.
splits=[]
def bound(x,*ys):
    splits.append(tuple(x-y for y in ys))
def tie(*xs):
    for k,x in enumerate(xs): bound(x,*xs[:k],*xs[k+1:])

# Two expansions of d_g and the reflected estimate for d_q.
bound(D,H+i,L+E,I+E)
bound(H+i,D,L+E,I+E)
bound(D,H+I,H+i,Q+n,I+E)
bound(Q+n,H+I,H+i,D,I+E)
# Coefficient of t in G T P_+ = L^2 W_0 + A^2 I K.
bound(2*L,L+l+W,2*A+I,2*A+i,A+I,T+E)
bound(2*A+i,L+l+W,2*A+I,2*L,A+I,T+E)
bound(A1+F1,J1+E,I1+E,L1+E)
# The k_1 and k_2 equations.
bound(J1+i,E+I1,J1)
bound(lam+i,P+E,lam)
bound(lam+l,R+E)
# Affine identities. Each participating maximum is attained at least twice.
for x,y in ((A,A1),(B,B1),(W,W1),(V,V1)): tie(x,y,zero)
for x,y,z in ((I,I1,i),(L,L1,l),(F,F1,f),(H,H1,h),(J,J1,j),(N,N1,n),(O,O1,o)):
    tie(x,y,z,zero)
tie(W,i,B,zero,n,o)
tie(V,l,A,n,o)
tie(lam,h,j,zero,n,o)
tie(Q,h,i,f,B,zero,n)
tie(U,j,l,f,A,zero,o)
tie(W,V1,i,l,A,B)
for x,y in ((S,S1),(Z,Z1)):
    bound(x,y,E)
    bound(y,x,E)

# Substitute n-o = lambda-h+j+1 in W(0), V(0) and use k_1, k_2.
tie(V,l,lam,h,j,zero,A)
tie(W,i,B,zero,lam,h,j)
tie(R+h,2*R,lam+l)
tie(P+j,P,2*P,lam+i,lam)

def verify(path):
    proof=json.loads(Path(path).read_text(encoding='utf-8'))
    # Each record proves target <= 0 under the cited branch assumptions.
    if not __debug__: raise RuntimeError('Run without -O or -OO.')
    assumptions=[]
    leaves=0
    for record in proof:
        assert all(type(x)==int for x in record)
        if record[0]==0:
            _,den,k,*tail=record
            assert den>0 and 0<=2*k<=len(tail) and (len(tail)-2*k)%3==0
            v=zero
            context=set()
            for m in range(0,2*k,2):
                idx,c=tail[m:m+2]
                assert 0<=idx<len(weak) and c>0
                v=v+c*weak[idx]
            for m in range(2*k,len(tail),3):
                idx,opt,c=tail[m:m+3]
                assert 0<=idx<len(splits) and 0<=opt<len(splits[idx]) and c>0
                v=v+c*splits[idx][opt]
                context.add((idx,opt))
            assert v==den*target
            leaves+=1
        else:
            kind,idx,*children=record
            assert kind==1 and 0<=idx<len(splits) and len(children)==len(splits[idx])
            context=set()
            for opt,ch in enumerate(children):
                assert 0<=ch<len(assumptions)
                context.update(assumptions[ch]-{(idx,opt)})
        assumptions.append(context)
    assert assumptions and not assumptions[-1]
    print(f'{len(weak)} inequalities, {len(splits)} maximum rules.')
    print(f'{leaves} integer combinations and {len(proof)-leaves} complete case splits verified.')
    print('8 nu(d_g) - 3 nu(I_0) <= 14 E.')

if __name__=='__main__':
    verify(Path(__file__).resolve().parent.parent/'data'/'pole_certificate.json')
