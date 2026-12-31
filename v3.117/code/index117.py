"""Classify the 154 common-pole assignments and check the last 22 by exact arithmetic."""
import limit
import csv
import re
from collections import Counter
from pathlib import Path

root = Path(__file__).resolve().parents[1]/'results'
splits = 'ABFHIJLNO'
letters = splits+'QZPSWV'
reflect = dict(zip(letters,'BAFJLHIONPSQZVW'))
mirror = [0,2,1,3,5,4,8,9,6,7,11,10]
marks = 'GKM'
swap = dict(zip(marks,'KGM'))
products = 'ABFGJO ABFHKN ABFILM AHIJO BHJLN AJKNOQ AJLMOZ BGHNOP BHIMNS FHLOW FIJNV'.split()

def read(name):
    with (root/name).open(encoding='ascii',newline='') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))

def parse(text):
    m = Counter({y:int(d or 1) for y,d in re.findall(r'([A-Z])(2?)',text)})
    assert text==(''.join(y+('2' if m[y]==2 else '') for y in letters if m[y]) or '-')
    return m

def flag(t):
    return [] if t=='-' else [set(map(int,f.split(','))) for f in t.split('/')]

def order(r):
    # Equations (11)-(13) of v3.116.
    x = {y:r.get('M'+y,0) for y in letters}
    g = {y:x[y]-r['G'+y] for y in splits}
    x['Z'] = g['H']+g['I']-g['L']+r['GZ']
    x['S'] = g['A']+g['F']-g['I']+r['GS']
    x['la'] = g['N']-g['I']+g['H']-g['L']
    # Recompute these three values at 1 using (8), independently of the values at 0.
    k = {y:x[y]-r['K'+y] for y in splits}
    assert x['Z']==k['H']+k['I']-k['L']+r['KZ']
    assert x['S']==k['J']+k['L']-k['I']+r['KS']
    assert x['la']==k['J']+k['O']-k['I']-k['L']
    tau = [sum(x.get(y,0) for y in p)+(x['la'] if j==3 else 0)
           for j,p in enumerate(products,1)]
    return x,tau

def positive(values):
    # Strict positivity in the relative interior, allowing zeros on proper faces.
    assert min(values)>=0 and max(values)>0

def check_layers(t,orders):
    layers = []
    previous = set()
    for top in flag(t['flag'])+[set(range(1,12))]:
        assert previous<top
        layer = top-previous
        values = [tau[min(layer)-1] for x,tau in orders]
        for j in layer:
            assert values==[tau[j-1] for x,tau in orders]
        if layers:
            positive([b-a for a,b in zip(layers[-1],values)])
        layers.append(values)
        previous = top

# Each displayed word includes the untracked multiplicities GP, KQ, MZ and MS
# when present. For 74 and 75 list the orientation with A at G.
first = {
    74: ('ABFJSW','HZV','FHIJLN2O2'),
    75: ('ABFJSW','HZV','FHIJLNOQP'),
    76: ('JSW','HZV','ABF2HIJLN2O2'),
    77: ('JSW','HZV','ABF2HIJLNOQP'),
    78: ('JSW','HZV','F2HIJLN2O2'),
    79: ('JSW','HZV','F2HIJLNOQP'),
    80: ('JSW','HZV','FHIJLN2O2'),
    81: ('JSW','HZV','FHIJLNOQP')}
last = {
    82: ('2,6','AFHIJLNQZPSW','-','BFHIJLNO2V'),
    83: ('2/2,6','AFHIJLNQZPSW','-','BFHIJLNO2V'),
    84: ('6/2,6','AFHIJLNQZPSW','-','BFHIJLNO2V'),
    85: ('6/2,6','AFHIJLNZPSW','-','BFHIJLNO2QV'),
    86: ('6/2,6','AFHIJLNZPSW','-','BFHIJLNO2V'),
    87: ('6/2,6','AFHIJLNZPSW','Q','BFHIJLNO2V')}

def first_group(c,t,orders):
    assert t['flag']=='1,2,3'
    if c>=76 or 'A' in t['G']:
        assert tuple(t[k] for k in marks)==first[c]
    g,k,m = (parse(t[p]) for p in marks)
    assert all(m[y]==1 for y in 'HJIL') and k['H']==g['J']==1
    assert all(g[y]==k[y]==0 for y in 'ILNO')
    assert g['W']==k['V']==k['Z']==g['S']==1
    assert (m['N'],m['O'],m['Q'],m['P']) in ((2,2,0,0),(1,1,1,1))
    assert m['A']==m['B']
    for x,tau in orders:
        assert x['W']==x['V']==0
        assert len(set(tau[:3]))==len(set(tau[3:]))==1
    positive([tau[3]-tau[0] for x,tau in orders])

def last_group(c,t,orders):
    assert tuple(t[k] for k in ('flag','G','K','M'))==last[c]
    gaps = []
    for x,tau in orders:
        u,d,l,e = (x[y] for y in 'BJLI')
        assert (x['H'],x['F'],x['N'],x['O'])==(d+u-l,d+e-l,e+d-u,d+l)
        assert (x['la'],x['Z'],x['S'],x['V'])==(2*d-e,d+u+e-2*l,d+l-e,2*u+l-2*e)
        gaps.append((2*u-l-x['Q'],2*l-e))
    for values in zip(*gaps):
        positive(values)

def main():
    table = read('common116.tsv')
    rays = [{k:int(v) for k,v in row.items()} for row in read('rays.tsv')]
    index = {t['cone_id']:t for t in table}
    assert len(index)==len(table)==154 and len(rays)==431
    columns = tuple(rays[0])
    assert set(columns)=={c+y for c in marks for y in letters}-{'GP','KQ','MZ','MS'}
    assert all(min(r.values())>=0 for r in rays)
    groups = [[],[],[],[]]
    contacts = {1:[], 2:[]}
    original = read('cones.tsv')
    orientations = Counter()
    oriented_rays = []
    nine_with_P = 0
    def cone(t):
        ids = list(map(int,t['ray_ids'].split(',')))
        assert ids==sorted(set(ids)) and 1<=ids[0]<=ids[-1]<=431
        return [rays[j-1] for j in ids]
    for t in table:
        c = int(t['class_id'])
        t2 = index[t['mirror_id']]
        assert t2['mirror_id']==t['cone_id'] and t2['class_id']==t['class_id']
        assert int(t['orbit_size'])==1+(t2!=t)
        assert flag(t2['flag'])==[{mirror[j] for j in f} for f in flag(t['flag'])]
        mu = {p:parse(t[p]) for p in marks}
        for p in marks:
            assert parse(t2[swap[p]])=={reflect[y]:v for y,v in mu[p].items()}
        assert all(sum(mu[p][y] for p in marks)<=1+int(y in 'FHIJLNO') for y in letters)
        C = cone(t)
        assert {tuple(r[swap[p]+reflect[y]] for p,y in columns) for r in C}=={
            tuple(r[q] for q in columns) for r in cone(t2)}
        for p,y in columns:
            assert bool(mu[p][y])==any(r[p+y] for r in C)
        support = ''.join(y for y in splits if mu['M'][y])
        assert set('FHJNO')<=set(support)
        orders = [order(r) for r in C]
        check_layers(t,orders)
        if support in ('AFHJLNO','BFHIJNO'):
            group = 0
        elif support==splits and t['flag']=='-':
            group = 1
            nine_with_P += int(mu['G']['P']>0)
            for ray,(x,tau) in zip(C,orders,strict=True):
                assert all(ray['G'+y]==0 for y in splits+'QZSWV')
                assert all(ray['K'+y]==0 for y in splits)
                assert x['B']+x['F']==x['H']+x['I']
        else:
            if t['flag']=='1,2,3':
                group = 2
                first_group(c,t,orders)
                row = int(t['cone_id'])
                src = original[row-1]
                assert all(t[k]==v for k,v in src.items())
                contact = parse(src['M'])
                assert contact['N']==contact['O']
                contacts[contact['N']].append((row,c))
                if c>=76 or 'A' in t['G']:
                    orientations[c] += 1
            else:
                group = 3
                assert ('A' in t['G'])!=('A' in t2['G'])
                if 'A' in t['G']:
                    last_group(c,t,orders)
                    oriented_rays.extend(map(int,t['ray_ids'].split(',')))
                    orientations[c] += 1
        groups[group].append(c)
    assert [len(contacts[k]) for k in (2,1)]==[5,5]
    assert sorted(contacts[2])==[(816,74),(818,74),(820,76),(822,78),(824,80)]
    assert sorted(contacts[1])==[(817,75),(819,75),(821,77),(823,79),(825,81)]
    assert orientations=={c:1 for c in range(74,88)}
    assert set.union(*(set(g) for g in groups))==set(range(1,88))
    assert [(len(g),len(set(g))) for g in groups]==[(56,28),(76,45),(10,8),(12,6)]
    assert nine_with_P==31
    assert (len(oriented_rays),len(set(oriented_rays)))==(180,62)
    print('All 154 assignments: layers and orders of Z,S,lambda checked at both endpoints.')
    print('All 76 nine-pole rows: zero contacts needed for normalization and unit u checked.')
    print('P meets zero in 31 rows. Oriented classes 82-87 use 180 ray entries, 62 distinct.')
    print('154 assignments in 87 reflection classes. All words and ray sets respect reflection.')
    print('Seven poles 56/28. Nine poles and empty flag 76/45. Classes 74-81 10/8. Classes 82-87 12/6.')
    print('All 22 remaining words, multiplicities, tracked supports and strict layer gaps verified.')
    print('Classes 74-81: two levels and integral W,V. Each branch has 5 assignments in 4 classes.')
    for k in (2,1):
        print('Multiplicity',k,'for N,O. (Data row, class):',sorted(contacts[k]))
    print('Classes 82-87: eight order identities on every oriented ray. Both strict interior bounds verified.')

if __name__=='__main__':
    main()
