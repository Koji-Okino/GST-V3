"""Check the positive-arc obstruction on v3.91's largest d=3 profile."""
from collections import Counter
from pathlib import Path
PROFILE = '111001122212212'

def arcs(word):
    w=word.upper()
    i=w.index('K')
    v=(w+w)[i+1:i+len(w)]
    a,b=v.split('N')
    return (a,b) if 'F' in a else (b[::-1],a[::-1])

def blocked(s):
    return (all(x in s for x in 'BCFG') and not s.count('H') and
            s.count('M')==2 and max(s.index('B'),s.index('F'))<s.index('G')<s.index('M'))

def eliminate(word):
    s,_=arcs(word)
    return blocked(s) or blocked(s[::-1].translate(str.maketrans('BCFGHIKNLM','CBGFIHNKML')))

def identities():
    """Check forced products and polynomial arithmetic in (21)-(28)."""
    from itertools import combinations
    letters='ABCDEFGHIJKLMNO'
    splits=list('12345')+[''.join(e) for e in combinations('12345',2)]
    degrees=dict(zip(letters,map(int,PROFILE)))
    # Keep only factors of nonzero degree after division by ABC.
    for edge,numer,denom in [('45','JOFG',''),('25','GHLM','B'),('34','FILM','C'),
                            ('23','HIJO','BC'),('14','HJLN','A'),('15','IJKM','A')]:
        forced=Counter(s for s,e in zip(letters,splits)
                       if degrees[s] and len(set(e)&set(edge))!=1)
        assert sum(degrees[s] for s in forced)==9
        assert forced+Counter(denom)==Counter(numer+'ABC')
    for edge in ['24','35']:
        assert all(len(set(edge)&set(splits[letters.index(c)]))!=1 for c in 'KN')
    # cJO = YH-XI, cLM = dHI+rXY. Multiply by monomials, then collect.
    def total(*expressions):
        terms=Counter()
        for expr in expressions:
            for k,v in expr.items():
                terms[''.join(sorted(k))]+=v
        return {k:v for k,v in terms.items() if v}
    def multiply(expr,mono,coef=1):
        return {k+mono:coef*v for k,v in expr.items()}
    jo={'YH':1,'XI':-1}
    lm={'dHI':1,'rXY':1}
    assert total(multiply(lm,'YH'),multiply(jo,'rXY',-1))==total({'YIdHH':1,'YIrXX':1})
    assert total(multiply(lm,'XI'),multiply(jo,'rXY'))==total({'XHdII':1,'XHrYY':1})
    # At f and g use additive exponent vectors of nonzero signed factors.
    # l,m,i are L(f),M(f),I(f); L,M,H are L(g),M(g),H(g); w is lambda.
    def diff(lhs,rhs):
        v=Counter(lhs)
        v.subtract(rhs)
        return v
    a=diff('lm','fi')
    b=diff('im','wl')
    c=diff('LM','gH')
    d=diff('ggM','wHL')
    a.update(b)
    assert a==diff('mm','fw')
    d.subtract(c)
    assert d==diff('ggg','wLL')
    a.subtract(d)
    a.subtract(c)
    a.subtract(c)
    assert a==diff('mmHH','fgMM')
    print('Verified forced products for the path, both expansions in (24) and ratios in (28).')
