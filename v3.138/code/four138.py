"""Check the last seven-mark candidate by quartic tests and 22 constant pivots."""
from pathlib import Path
from math import gcd, prod
from collections import Counter
import json
import limit
from flint import fmpz_mat, fmpq_mpoly_ctx
from cubic135 import rows, unit, add, sub, scl, mul, sgn
from simple137 import start
from real138 import orbits, records

ROOT = Path(__file__).resolve().parents[1]
WORD = 'AGkbllM'


def tests(k):
    """Adjoin all tests at weight four. Quotient indices include leading zeros."""
    base,n,h = start(WORD,'-',k)
    assert (n,h)==(15,6)
    marks = WORD[k+1:] + WORD[:k].swapcase()
    hidden = [c for c in 'FHIJLNO' if c not in WORD.upper()]
    pole = WORD[k].upper()
    x = [{}] + [unit(i) for i in range(1,len(marks))]
    pos,eq = [],[]
    for v,b,e in rows:
        d = b[pole]
        r = e + int(not d)
        if r>4:
            continue
        ins = [j for j,g in enumerate(marks.upper()) if not b[g]]
        pairs = [(unit(len(marks)+i),unit(30+i)) for i,g in enumerate(hidden) if not b[g]]
        assert 9-r == len(ins)+2*len(pairs)
        factors = pairs + [(x[j],{}) for j in ins]
        lead = [{():d} if d else {}]
        for i in (12,40,50,60):
            lead.append(add(*(scl(t,unit(i+j)) for j,t in enumerate(v[:4]))))
        # Successive series divisions from (6) of v3.137, with z = -1/X.
        a = lead.copy()
        for s,p in factors:
            for j in range(1,5):
                a[j] = sub(a[j],mul(s,a[j-1]))
                if j>=2:
                    a[j] = sub(a[j],mul(p,a[j-2]))
        # Multiply the ordinary divisor, then compare leading coefficients.
        divisor = [{():1}]
        for s,p in factors:
            step = [{():1}, scl(-1,s)] + ([p] if p else [])
            coeff = [{} for _ in range(len(divisor)+len(step)-1)]
            for j,f in enumerate(divisor):
                for i,g in enumerate(step):
                    coeff[i+j] = add(coeff[i+j],mul(f,g))
            divisor = coeff
        assert len(divisor)==10-r
        residual = [scl((-1)**j, f) for j,f in enumerate(lead)]
        for j in range(5):
            t = residual[j]
            assert t == scl((-1)**j,a[j])
            for i in range(5-j):
                residual[i+j] = sub(residual[i+j],mul(t,divisor[i]))
        assert not any(residual)
        if r<4:
            if a[4]:
                eq.append(a[4])
            continue
        for j,g in enumerate(marks):
            if j in ins:
                continue
            sign = sgn(b[g.upper()])*(-1)**(g.islower()+WORD[k].isupper()+sum(t>j for t in ins))
            val = {}
            for i,f in enumerate(a):
                val = add(mul(val,x[j]),scl((-1)**i,f))
            pos.append(scl(sign,val))
    return base+[pos,eq]


def verify(k,piv,positive,equations):
    assert type(k) is int and k in (1,2)
    base = tests(k)
    print('Seed 1',WORD,k,WORD[k].upper(),WORD[k+1:]+WORD[:k].swapcase())
    print('Base counts',*map(len,base))
    ring = fmpq_mpoly_ctx.get(tuple('x'+str(i) for i in range(1,12)))
    free = ring.gens()
    var = dict(enumerate(free,1))
    zero,one = ring.constant(0),ring.constant(1)

    def image(g):
        return sum((a*prod((var[j] for j in m),start=one) for m,a in g.items()),zero)

    # At weight j solve only for the new variables of weight j.
    groups = [list(range(12,16)),[*range(40,44),*range(30,36)],
              list(range(50,54)),list(range(60,64))]
    dets = []
    for j,(w,indices) in enumerate(zip(groups,piv,strict=True)):
        B = base[2*j+1]
        assert len(w)==len(indices)==len(set(indices))
        assert all(type(i) is int and 0<=i<len(B) for i in indices)
        C = fmpz_mat([[B[i].get((t,),0) for t in w] for i in indices])
        dets.append(int(C.det()))
        assert dets[-1]
        Z = C.inv()
        for t in w:
            var[t] = zero
        u = [image(B[i]) for i in indices]
        for t,l in enumerate(w):
            var[l] = -sum((Z[t,h]*v for h,v in enumerate(u)),zero)
        assert all(not image(B[i]) for i in indices)
    print('Pivot determinants',*dets)
    forms = [[image(f) for f in group] for group in base]
    total = zero
    selected = []
    assert positive and gcd(*(z for _,z in positive+equations))==1
    for factors,z in positive:
        assert type(z) is int and z>0 and sum(j for j,i in factors)==4
        term = one
        for j,i in factors:
            assert type(j) is int and 1<=j<=4
            assert type(i) is int and 0<=i<len(forms[2*j-2])
            term *= forms[2*j-2][i]
        assert term and term.total_degree()==4
        total += z*term
        selected.append(tuple(j for j,i in factors))
    for (j,i,m),z in equations:
        assert type(j) is int and 1<=j<=4 and type(z) is int and z
        assert type(i) is int and 0<=i<len(forms[2*j-1]) and i not in piv[j-1]
        assert len(m)==4-j and all(type(t) is int and 1<=t<=11 for t in m)
        term = forms[2*j-1][i]*prod((var[t] for t in m),start=one)
        assert term and term.total_degree()==4
        total += z*term
    assert total==zero
    print('Strict products',sorted(Counter(selected).items()))
    print('Equation counts',sorted(Counter(j for (j,i,m),z in equations).items()))
    print('Nonzero weights',len(positive),len(equations),len(positive)+len(equations))
    print('Maximum weight digits',max(len(str(abs(z))) for _,z in positive+equations))
    print('Zero quartic coefficients in eleven variables: 1001')


if __name__=='__main__':
    verify(*json.loads((ROOT/'data/four138.json').read_text('ascii')))
    table = orbits()
    used = {rec[0] for rec in records()}
    assert table[1][0]==WORD and set(table)-used=={1,2}
    assert table[2][1]=={'AGkbM','AmBKg'}
    print('After the cubic and quartic exclusions: seed 2, AGkbM and AmBKg')
