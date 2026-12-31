"""Check the two boundary coefficients in (26) by binomial convolution.

The finite tests supplement the proof on p. 12. Work in A[v] with
independent b_1,...,b_i. Reconstruct U by truncation, multiply by
(1-vz)^c and compare with the predicted v-orders and leading terms.
"""
from pathlib import Path
from runpy import run_path
from math import gcd
from fractions import Fraction as Q
import re
root=Path(__file__).resolve().parents[1]
run_path(str(root/'code'/'limit.py'))


def dense(s):
    return ''.join(s.split())


def check_text():
    tex=(root/'paper.tex').read_text(encoding='utf8')
    ja=(root/'PROOF_ja.md').read_text(encoding='utf8')
    eq=re.findall(r'\\begin\{equation\}(.*?)\\end\{equation\}',tex,re.S)[25]
    jp=next(x for x in ja.split('$$')[1::2] if r'\tag{26}' in x)
    correct=r'J_MP&=P\capv^{M-i+1}B=\bigoplus_{n>M}Ab_n.'
    lead=r'b_n\equiv\frac{-c(-1)^{n-i-1}}{n-i}\binom{c-1}{n-i-1}b_iv^{n-i}\pmod{v^{n-i+1}B}.'
    for s,t in [(eq,tex),(jp,ja)]:
        assert correct in dense(s)
        assert r'v^{M-i}B' not in dense(t)
        assert lead in dense(t)
        assert r'1,b_{i+1},\ldots,b_M' in dense(t)


def binoms(c,n):
    a=[Q(1)]
    for k in range(1,n+1):
        a.append(a[-1]*(k-1-c)/k)
    return a


def inspect(H,M,i):
    # up[k]=[x^k](1-x)^(-c), dn[k]=[x^k](1-x)^c.
    c=Q(M,H)
    up=binoms(-c,i)
    dn=binoms(c,M+2)
    deriv=binoms(c-1,M+2)
    orders={}
    for n in range(i+1,M+3):
        # coeff of b_l v^(n-l), taking b_0=1
        row={n-l:sum(up[k-l]*dn[n-k] for k in range(l,i+1))
             for l in range(i+1)}
        row={r:x for r,x in row.items() if x}
        orders[n]=min(row)
        assert orders[n]==n-i
        assert row[orders[n]]==-c*deriv[n-i-1]/(n-i)
    # Include A itself in the comparison, with order 0.
    assert len(set(orders.values())|{0})==M+3-i
    for start in range(1,M-i+3):
        assert [n for n,v in orders.items() if v>=start]==list(range(i+start,M+3))
    assert orders[M]==M-i and orders[M+1]==M-i+1
    assert [n for n,v in orders.items() if v>=M-i]==[M,M+1,M+2]
    assert [n for n,v in orders.items() if v>=M-i+1]==[M+1,M+2]
    return len(orders)


if __name__=='__main__':
    check_text()
    cases=[(H,M,i) for H in range(3,21) for M in range(3,21)
           if gcd(H,M)==1 for i in range(1,M-1) if H*M>(i+1)*H+2*M]
    count=sum(inspect(*t) for t in cases)
    # Explicit counterexample to the earlier intersection for i=2.
    assert (6,7,2) in cases
    lead=binoms(Q(7,6),6)
    assert lead[5] and lead[6]
    print('Equation (26), leading term and quotient basis agree with the required formulas.')
    print('H=6 M=7 i=2 orders 5 6 leading scalars',lead[5],lead[6])
    print(len(cases),'admissible triples,',count,'coefficients checked over Q.')
    print('In every case the former cutoff admits b_M and the corrected cutoff first admits b_(M+1).')
