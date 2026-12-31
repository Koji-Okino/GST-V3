"""Expand with rational coefficient dictionaries and exercise single-entry mutations."""
import limit
import contextlib, io, json
from fractions import Fraction
from collections import defaultdict
from sympy import Poly, QQ
from reductions import ROOT, system, eliminate, TARGET
import order113 as signs

def terms(y,seq):
    return [(m,Fraction(int(c.p),int(c.q))) for m,c in Poly(y,*seq,domain=QQ).terms()]

def add(target,m,c):
    target[m]+=c
    if not target[m]:del target[m]

def polynomial():
    n=0
    for record in json.loads((ROOT/'data/identities.json').read_text('ascii')):
        case=record['type']
        with contextlib.redirect_stdout(io.StringIO()):
            eq,seq=eliminate(*system(case))
        a=[terms(y,seq) for y in eq]
        total=defaultdict(Fraction)
        for m,c in terms(TARGET[case],seq):add(total,m,-c*record['denominator'])
        def accumulate(j,exp,k):
            for m,c in a[j]:
                add(total,tuple(i+h for i,h in zip(m,exp)),k*c)
        for j,exp,k in record['multipliers']:accumulate(j,exp,k)
        assert not total
        for j,exp,k in record['multipliers']:
            accumulate(j,exp,1)
            assert total
            n+=1
            accumulate(j,exp,-1)
            assert not total
    assert n==274
    print('Rational convolution: 5 identities. Single +1 perturbations detected:',n)

def real():
    data=json.loads((ROOT/'data/order113.json').read_text('ascii'))
    n=empty=0
    def rejected(rows,cert):
        try:signs.verify(rows,cert)
        except AssertionError:return True
        return False
    for case in signs.signs():
        key=signs.string(case[0])
        if key not in data:continue
        rows,_=signs.system(case)
        cert=data[key]
        signs.verify(rows,cert)
        assert rejected(rows,[cert[0],[],cert[2]])
        empty+=1
        for group in cert:
            for pair in group:
                old=pair[1]
                pair[1]+=1 if old>0 else -1
                assert rejected(rows,cert)
                pair[1]=old
                n+=1
        signs.verify(rows,cert)
    assert (n,empty)==(274,6)
    print('Log rows: single unit perturbations detected:',n)
    print('Missing strict group rejected:',empty)
if __name__=='__main__':
    polynomial()
    real()
