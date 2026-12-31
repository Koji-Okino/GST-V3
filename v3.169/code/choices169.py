"""Update precisely six entries in the inherited choice bounds."""
import limit
from pathlib import Path
from csv import DictReader
from collections import Counter

base = Path(__file__).resolve().parents[1] / 'results'
def rows(stem):
    with (base/(stem+'.tsv')).open(encoding='ascii',newline='') as file:
        return list(DictReader(file,delimiter='\t'))

def table():
    old=rows('choices167')
    keys=lambda r:(r['profile'],r['observed'])
    cases={keys(r):i for i,r in enumerate(rows('lifts168'),1)}
    assert len(cases)==18 and set(cases)=={keys(r) for r in old if r['new_bound']=='2'}
    assert len(old)==len(set(map(keys,old)))==2016
    lines=['profile\tobserved\tbound167\trow168\targument169\tbound169']
    pending=[]
    groups=Counter()
    bounds=Counter()
    for r in old:
        prof,obs=keys(r)
        i=cases.get((prof,obs))
        if i in (17,18):why='opposite_ratios'
        elif i in (5,16):why='two_traces'
        elif i in (10,12):why='quartic_square'
        elif i is not None:
            why='open'
            pending.append(i)
        else:why='inherited'
        bound=2 if why=='open' else 1
        groups[prof]=max(groups[prof],bound)
        bounds[bound]+=1
        lines.append('\t'.join([prof,obs,r['new_bound'],str(i or '-'),why,str(bound)]))
    assert bounds=={1:2004,2:12}
    assert Counter(groups.values())=={1:184,2:12}
    assert sorted(pending)==[1,2,3,4,6,7,8,9,11,13,14,15]
    print('Number of choices by bound',sorted(bounds.items()))
    print('Profiles by maximum bound',sorted(Counter(groups.values()).items()))
    print('Still open',*sorted(pending))
    return ('\n'.join(lines)+'\n').encode('ascii')

if __name__=='__main__':
    assert table()==(base/'choices169.tsv').read_bytes()
    print('All 2016 rows of choices169.tsv verified.')
