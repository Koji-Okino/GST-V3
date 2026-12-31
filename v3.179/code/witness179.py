"""A straight-line certificate for H^2 in the ideal of the six equations.
Use rational polynomial addition and multiplication only for the certificate.
The six inputs are expanded from (33), without any basis computation.
"""
from pathlib import Path
from runpy import run_path
src=Path(__file__).resolve().parent
run_path(str(src/"limit.py"))
import json
from flint import fmpq, fmpq_mpoly_ctx

ctx=fmpq_mpoly_ctx.get(["c","b","z","a","H"],ordering="degrevlex")
c,b,z,a,H=ctx.gens()
# Ascending in t. Coefficients of A^2 and M^3 by convolution.
def times(p,q):
    r=[ctx.constant(0) for i in range(len(p)+len(q)-1)]
    for i,v in enumerate(p):
        for j,w in enumerate(q):
            r[i+j]+=v*w
    return r
A=[c,b,-3,1]
M=[a,-2,1]
U=times(A,A)
V=times(times(M,M),M)
R=[u-H*v for u,v in zip(U,V)]
S=[u+H*v for u,v in zip(U,V)]
for i in range(6,2,-1):
    for j,v in enumerate([-c,b,3,1]):
        R[i-3+j]-=R[i]*v
T=[-S[i+1]*fmpq(1,6) if i%2==0 else 0 for i in range(5)]
W=times(T,[z,-6,1])
polys=R[:3]+[S[i]-W[i] for i in (4,2,0)]
instructions=json.loads((src.parent/"results/identity179.json").read_text("ascii"))
assert len(instructions)==57
for row in instructions:
    out=ctx.constant(0)
    for index,terms in row:
        assert 0<=index<len(polys)
        coeff=ctx.from_dict({tuple(m):fmpq(s) for m,s in terms})
        out+=coeff*polys[index]
    polys.append(out)
assert polys[-1]==H**2
print("Six inputs, 57 polynomial linear combinations over QQ, final result H^2.")
