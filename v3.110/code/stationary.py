"""Stationary A, B, F. Verify a proof by integer linear combinations and finite disjunctions.
Adapted from the proof checker of GST v3.104. No LP solver needed to verify.
"""
import limit
import json
from pathlib import Path
class Row(tuple):
    def __add__(self,other): return Row(a+b for a,b in zip(self,other,strict=True))
    def __sub__(self,other): return Row(a-b for a,b in zip(self,other,strict=True))
    def __rmul__(self,c): return Row(c*a for a in self)
    def __neg__(self): return (-1)*self

size=21
(I,L,I1,L1,R,P,Q,h,i,j,l,n,o,hh,ii,jj,ll,nn,oo,ww,vv)=(Row(int(s==k) for k in range(size))for s in range(size))
zero=0*I
A=B=A1=B1=F=F1=f=zero
# Upper-case letters denote pole orders at 0 or 1 except R,P,Q,U,lam.
# R=r, P=p and U denotes the parameter called P in the paper.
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
weak=[]
splits=[]
def bound(x,*ys):
    splits.append(tuple(x-y for y in ys))
def tie(*xs):
    for k,x in enumerate(xs): bound(x,*xs[:k],*xs[k+1:])

for x,y in ((W,W1),(V,V1)):tie(x,y,zero)
for x,y,z in ((I,I1,i),(L,L1,l),(H,H1,h),(J,J1,j),(N,N1,n),(O,O1,o)):tie(x,y,z,zero)
tie(lam,h,j,zero,n,o)
tie(R+h,2*R,lam+l)
tie(P+j,P,2*P,lam+i,lam)
for a in [(W,i,n,o),(V,l,n,o),(Q,h,i,n),(U,j,l,o),(W,V1,i,l),(V,l,lam,h,j),(W,i,lam,h,j),(Z,Z1,h,i),(S,S1,j,l)]:
    for x in a: bound(x,*(y for y in a if x!=y),zero)
def add(a,*b):
   for c in b:weak.append(c-a)
def combine(a,*b):
   add(a,*b);bound(a,*b)
for a,t,u,z in ((hh,H,H1,h),(ii,I,I1,i),(jj,J,J1,j),(ll,L,L1,l),(nn,N,N1,n),(oo,O,O1,o)):
    combine(a,t,u,zero)
    add(a,z)
combine(vv,V,V1);combine(ww,W,W1)
weak.extend([-vv,-ww])
add(ii+oo,ll+nn);add(ll+nn,ii+oo)
combine(hh+ii-nn,zero,Q)
combine(jj+ll-oo,zero,U)
add(hh+ii-ll,Z,Z1)
add(jj+ll-ii,S,S1)
bound(hh+ii,Z+ll,Z1+ll,zero)
bound(jj+ll,S+ii,S1+ii,zero)
tie(hh+nn,jj+oo,lam+ii+ll)
add(hh+jj+ii+oo,ii+jj+nn+vv,hh+ll+oo+ww)
target=hh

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
    print('At every place the monic H has pole order zero.')

if __name__=='__main__':
    verify(Path(__file__).resolve().parents[1]/'data'/'stationary.json')
