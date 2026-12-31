"""Collect the original quartic first, then use an integral parametrization."""
from functools import lru_cache
from math import prod
import json
import limit
from flint import fmpz_mpoly_ctx
from four138 import ROOT, tests
from dense135 import rows
from simple137 import build
from series138 import dense


def determinant(matrix):
    # Laplace expansion on subsets of available columns.
    @lru_cache(None)
    def go(cols):
        if not cols:
            return 1
        row = matrix[len(matrix)-len(cols)]
        return sum((-1)**j*row[c]*go(cols[:j]+cols[j+1:]) for j,c in enumerate(cols) if row[c])
    return go(tuple(range(len(matrix))))


def fourth(X,one,zero):
    # v3.137 (5)-(7) specialized to the signed chart kbllMa.
    xs = [zero] + [X[i] for i in range(1,6)]
    A,B,origin = [],[],[]
    for number,(v,b,e) in enumerate(rows()):
        n = e + (b['G']==0)
        if n>4:
            continue
        # Ordinary reversed finite divisor in t = 1/X.
        f = [one]+[zero]*4
        slots = [i for i,s in enumerate('KBLLMA') if b[s]==0]
        hidden = [i for i,s in enumerate('FHIJNO') if b[s]==0]
        assert 9-n == len(slots)+2*len(hidden)
        for i in slots:
            f = [f[0]]+[f[j]-xs[i]*f[j-1] for j in range(1,5)]
        for i in hidden:
            f = [f[0]]+[f[j]-X[6+i]*f[j-1]+(X[30+i]*f[j-2] if j>=2 else zero)
                        for j in range(1,5)]
        top = [one*b['G']]
        for d,j in enumerate((12,40,50,60),1):
            top.append((-1)**d*sum((c*X[j+i] for i,c in enumerate(v)),zero))
        q = []
        for r,t in enumerate(top):
            q.append(t-sum((q[j]*f[r-j] for j in range(r)),zero))
        if n<4:
            if q[4]:
                B.append(q[4])
            continue
        for i,c in enumerate('KBLLMA'):
            if i in slots:
                continue
            block = b[c]*[-1,-1,-1,-1,1,-1][i]
            div = prod(1 if j<i else -1 for j in slots)
            # The leading block difference at upper-case G is negative.
            sign = -1 if block*div>0 else 1
            A.append(sign*sum((q[j]*xs[i]**(4-j) for j in range(5)),zero))
            origin.append((number,i,sign))
    assert origin[17]==(25,2,-1) and origin[43]==(89,1,1)
    return A,B


def main():
    k,piv,positive,equations = json.loads((ROOT/'data/four138.json').read_text('ascii'))
    assert k==1
    base = tests(k)
    keys, S, E, _, _ = dense('AGkbllM','-',k)
    for a,b in zip((S,E),build('AGkbllM','-',k),strict=True):
        for col,target in zip(a,b,strict=True):
            assert {m:z for m,z in zip(keys,col.vector,strict=True) if z}==target
    print('Additional cubic comparison for seed 1',len(S),len(E))
    groups = [list(range(12,16)),[*range(40,44),*range(30,36)],
              list(range(50,54)),list(range(60,64))]
    names = [*range(1,12),*sum(groups,[])]
    ring = fmpz_mpoly_ctx.get(tuple('u'+str(i) for i in names))
    X = dict(zip(names,ring.gens(),strict=True))
    zero,one = ring.constant(0),ring.constant(1)
    def expand(f):
        return sum((a*prod((X[i] for i in m),start=one) for m,a in f.items()),zero)
    forms = [[expand(f) for f in g] for g in base]
    A4,B4 = fourth(X,one,zero)
    assert [A4,B4]==forms[6:]
    print('All 71 strict and 29 equation columns at weight four match.')
    assert sorted(i for fs,z in positive for j,i in fs if j==4)==[17,43]
    print('Selected tests: row 25 at the first L with sign -1, row 89 at B with sign +1.')
    # Sum all terms before applying the substitutions.
    total = zero
    values = []
    for fs,z in positive:
        f = prod((forms[2*j-2][i] for j,i in fs),start=one)
        total += z*f
        values.append(f)
    for (j,i,m),z in equations:
        f = forms[2*j-1][i]*prod((X[t] for t in m),start=one)
        total += z*f
        values.append(f)
    print('Collected terms before substitution',len(total.to_dict()))
    # Scale the free variables by a common nonzero integer to solve over Z.
    # This preserves vanishing, since those eleven symbols stay independent.
    sub = {i:576*X[i] for i in range(1,12)}
    def substitute(f):
        return f.compose(*(sub.get(i,zero) for i in names))
    for j,(ids,indices) in enumerate(zip(groups,piv,strict=True)):
        mat = [[base[2*j+1][r].get((i,),0) for i in ids] for r in indices]
        d = determinant(mat)
        assert d==[1,-8,-4,-18][j]
        const = [substitute(forms[2*j+1][r]) for r in indices]
        for c,i in enumerate(ids):
            # Cramer's rule with the chosen column expanded explicitly.
            numer = zero
            for a,value in enumerate(const):
                minor = [row[:c]+row[c+1:] for b,row in enumerate(mat) if b!=a]
                numer -= ((-1)**(a+c)*determinant(minor))*value
            sub[i],rem = divmod(numer,one*d)
            assert not rem
        assert all(not substitute(forms[2*j+1][r]) for r in indices)
    assert not substitute(total)
    for f in values:
        # Once the sum is zero, incrementing a single weight leaves this summand.
        assert substitute(f)
    print('All 22 pivots checked with integer arithmetic.')
    print('Vanishing verified after substitution. Unit changes detected',len(values))


if __name__=='__main__':
    main()
