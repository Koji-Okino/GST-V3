"""Exact checks on the six words of GST v3.122 (74).

Read remaining122.json from the distribution's data directory, or pass the
directory or file as one argument. Only the Python standard library is used.
All symbols in monomial calculations denote positive absolute ratios.
"""
from collections import Counter
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Assertions are required")

blocks = dict(zip("ABFGHIJKLMNO", "1 2 12 13 14 15 23 24 25 34 35 45".split()))
quadratics = "FHIJLNO"
# For each contrast give the invisible factors and |b_G|, |b_K|.
spec = {
    "U": ((0, 1,-1, 1,-1), "AJLMO", 1, 2),
    "V": ((1,-1, 0,-1, 1), "FHLO",  1, 2),
    "W": ((1,-1, 1, 0,-1), "FIJN",  2, 1),
    "T": ((1, 0, 1,-1,-1), "BHIMN", 2, 1),
    "34":((0, 0, 1,-1, 0), "ABFILM",1, 1),
    "23":((0, 1,-1, 0, 0), "AHIJO", 1, 1),
    "14":((1, 0, 0,-1, 0), "BHJLN", 1, 1),
    "35":((0, 0, 1, 0,-1), "ABFHKN",1, 0),
    "R": ((1,-1,-1, 0, 1), "FGLN",  0, 1),
}
residue = dict(U="U", V="V", W="W", T="T", R="rs")
coeff = {}
for k,(v, factors, g, m) in spec.items():
    assert sum(v) == 0
    coeff[k] = c = {a: sum(v[int(i)-1] for i in b) for a,b in blocks.items()}
    assert ''.join(a for a in blocks if not c[a]) == factors
    assert (abs(c["G"]), abs(c["K"])) == (g,m)
    assert sum(1 + (a in quadratics) for a in factors) + len(residue.get(k,'')) == 9


def gaps(word, doubles, k):
    """Residual signs after division by the real invisible factors."""
    values = []
    parity = 1
    for a in word:
        b = coeff[k][a.upper()]
        if not b:
            if a.upper() not in doubles:
                parity *= -1
        else:
            values.append((a.upper(), b * parity * (-1 if a.islower() else 1)))
    degree = len(residue.get(k, ''))
    # Signs at the next half turn differ by (-1)^degree.
    start, v = values[0]
    values.append((start, v * (-1)**degree))
    out = [a+b for (a,x),(b,y) in zip(values,values[1:]) if x*y < 0]
    assert len(out) == degree, (word,k,out)
    return out


def reflection(word, doubles):
    """Reverse the half turn starting at old B, relabel and normalize A."""
    swap = {a:b for a,b in zip('12345','21435')}
    names = {''.join(sorted(swap[s] for s in b)):a for a,b in blocks.items()}
    new = {a:names[b] for a,b in blocks.items()}
    k = word.upper().index('B')
    letters = ''
    for j in range(k,k-len(word),-1):
        a = word[j]
        b = new[a.upper()]
        letters += b.lower() if a.islower() != (j<0) else b
    if letters[0] == 'a':
        letters = letters.swapcase()
    assert letters.startswith('A')
    return letters, ''.join(sorted(new[c] for c in doubles))


def combine(*terms):
    """Add formal vectors with signed multiplicities, keeping negative entries."""
    answer = Counter()
    for n, row in terms:
        for c, value in row.items():
            answer[c] += n*value
    return {c:k for c,k in answer.items() if k}


def diff(x,y):
    return combine((1,Counter(x)),(-1,Counter(y)))


def monomial(k, doubles):
    # The common ratio C equals (|b_K|/|b_G|) times the root product.
    _, factors, g, m = spec[k]
    assert g*m
    roots = ''.join(c * (1+(c in doubles)) for c in factors if c != 'M')
    return diff(roots + residue.get(k,'') + '2'*(m==2), '2'*(g==2))


def check_products():
    for d in ('HJN','HJO','HNO'):
        C = {k:monomial(k,d) for k in ('U','V','W','T','34','23','14')}
        # E(X,Y) is the logarithm of the quotient from rows X,Y.
        def E(x,y):
            return combine((1,C[x]),(-1,C[y]))
        main = combine((1,E('U','V')),(1,E('W','T')))
        assert main == diff('AUW'+'J'*(2+2*('J' in d)), 'BHHHHVT')
    # Here d=HNO, so J is the product of a nonreal pair.
    assert C == dict(U=diff('2AJLOOU',''), V=diff('2FHHLOOV',''),
                     W=diff('FIJNNW','2'), T=diff('BHHINNT','2'),
                     **{'34':diff('ABFIL',''), '23':diff('AHHIJOO',''),
                        '14':diff('BHHJLNN','')})
    eu = E('U','14')
    assert combine((1,E('T','14')), (1,E('U','23'))) == diff('UT','HHJ')

    ei = E('34','V')
    el = E('23','U')
    ej = E('W','34')
    assert eu == diff('2AOOU','BHHNN')
    assert ei == diff('ABI','2HHOOV')
    assert el == diff('HHI','2LU')
    assert ej == diff('JNNW','2ABL')
    assert combine((1,ei),(1,eu)) == diff('AAIU','HHHHNNV')
    assert combine((1,ei),(-1,el)) == diff('ABLU','HHHHOOV')
    assert combine((1,ej),(-1,el),(1,ei),(1,eu)) == diff('AJWUU','HHHHHHBV')
    assert combine((1,ej),(1,eu)) == diff('JWOOU','HHBBL')
    print('G/K root products and HNO exponent identities verified.')


def check_sums():
    # At a double pole all visible contrasts have the same root sum.
    def total(k, pole):
        assert coeff[k][pole]
        factors = spec[k][1]
        return Counter(''.join(c*(1+(c in 'HNO')) for c in factors) + residue.get(k,''))
    DH = combine((1,total('W','H')),(-1,total('R','H')))
    assert DH == combine((1,diff('I','G')),(1,diff('J','G')),(1,diff('G','O')),
                         (1,diff('W','M')),(1,diff('O','r')),(1,diff('M','s')),
                         (-1,Counter('L')))
    DO = combine((1,total('W','O')),(-1,total('35','O')))
    assert DO == diff('IJW','ABHHK')
    print('Both double-pole sum comparisons verified.')


def main(path):
    if path.is_dir():
        path /= 'remaining122.json'
    records = json.loads(path.read_text('ascii'))
    expected = {(2,'AGkNbHMJ','HJN'), (2,'AoGkNbHM','HNO'), (2,'AoGkNbMJ','JNO'),
                (2,'AoGkbHMJ','HJO'), (7,'AoGkNNbHMJ','HJO'), (7,'AoGkNhNbMJ','HJO')}
    assert len(records) == 6 and set(map(tuple,records)) == expected
    for i, word, d in records:
        marks = word.upper()
        assert all(marks.count(c)==1 for c in 'ABGKM'+d)
        assert all(marks.count(c) in (0,2) for c in quadratics if c not in d)
        image = reflection(word,d)
        assert reflection(*image) == (word,d)
        if d == 'JNO':
            assert image == ('AoGkNbHM','HNO')
            print(i,word,d,'reflects to',*image)
            continue
        # Ordered on the decreasing positive x arc from K to G.
        k = marks.index('K')
        arc = marks[k:]+marks[:k]
        assert arc.endswith('G')
        def ordered(chain):
            return all(arc.index(c)<arc.index(e) for c,e in zip(chain,chain[1:]))
        tests = {k:gaps(word,d,k) for k in 'UVWT'}
        if d == 'HNO':
            assert ordered('KNBHMAOG')
            assert tests == dict(U=['BH'],V=['BM'],W=['MA'],T=['KA'])
            assert gaps(word,d,'R') == ['AO','HM']
            assert all(not gaps(word,d,e) for e in ('34','23','14','35'))
            print(i,word,d,'U V W T R: BH BM MA KA AO HM')
        else:
            assert 'H' in d and 'J' in d and ordered('KHMJAG') and ordered('KBMAG')
            assert tests['U'] in (['BH'],['BG'])
            assert (tests['V'],tests['W'],tests['T']) == (['BM'],['MA'],['JA'])
            print(i,word,d,'U V W T:',*(tests[k][0] for k in 'UVWT'))
    check_products()
    check_sums()
    print('Six input words, four HJ comparisons, one HNO case and one reflected case.')


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'data')
