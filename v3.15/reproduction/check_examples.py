"""Rebuild the tabular extracts and four concrete designs. No SAT solver."""
from pathlib import Path
import csv, io, sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from profiles import *
from verify_reuse import residual
from reuse import build
from family import family

target=ROOT/'examples'
def compare(name,raw):
    path=target/name
    if sys.argv[1:]==['--write']:
        path.write_bytes(raw)
    assert path.read_bytes()==raw
    print('PASS',name)
def table(name,heads,rows):
    o=io.StringIO()
    w=csv.writer(o,lineterminator='\n')
    w.writerow(heads)
    w.writerows(rows)
    compare(name,o.getvalue().encode())
def both(w,r):
    picked=list(FIXED)
    live=ALLMASK
    for i,k in enumerate(ORDER):
        for t,m in zip(G[k],FAIL[k]):
            a,b=weight(t)
            if spectrum(i+1,live&m)[w-a,r-b]:
                w-=a
                r-=b
                picked.extend(t)
                live &= m
                break
        else:
            raise AssertionError(k)
    return sorted(picked)
def main():
    assert sys.argv[1:] in ([],['--write'])
    cat=set(map(frozenset,F))
    p=load('data/profiles.json')
    for name,w,r in [('least_violations',216,52),('most_old_reduced',231,57),('v314',237,57)]:
        ids=both(w,r) if name!='v314' else unrank(p['v314_profile_index'])
        pos=rank(ids)
        assert unrank(pos)==ids and weight(ids)==(w,r)
        assert residual([V[i] for i in ids])==cat
        compare(name+'.json',dump(dict(index=pos,record_ids=ids,total_violations=w,
                       shared_with_v313=r,records=[ROWS[i] for i in ids])))
        print('index',pos,'W',w,'overlap',r)
    ex=build(127)
    assert ex['records'][-1]==OLD14[65] and ex['total_violations']==434
    assert residual([frozenset(row['removed']) for row in ex['records']])==cat
    compare('most_old_unrestricted.json',dump(ex))
    states,cells,names=family()
    def fmt(t):return ' '.join(map(str,sorted(t)))
    table('states.csv',['state','a','b'],((i,a,b) for i,(_,a,b) in enumerate(states)))
    table('cells.csv',['cell','name','size','optimal_bits','state_ids'],(
        (i,names[i],len(c),(len(c)-1).bit_length(),fmt(c)) for i,c in enumerate(cells)))
    table('joint_counts.csv',['W','overlap_v313','six_W','six_overlap_v313','profiles'],(
        (a,b,a-1,b-1,n) for (a,b),n in sorted(spectrum().items())))
    table('tests.csv',['test','essential_in_list','private_candidates','cells','six_cells'],(
        (i,int(i in p['essential_indices']),p['essential_private_counts'].get(str(i),0),fmt(q),fmt(q-{139}))
         for i,q in enumerate(TESTS)))
    table('dictionary.csv',['id','bits','violations','possible','universal','v313_exact','v314_exact','cell_ids']+
          ['state_'+str(i) for i in range(45)],(
          [i,row['bits'],len(V[i]),int(i in p['possible']),int(i in p['always']),
          OLD.index(row) if row in OLD else '',OLD14.index(row) if row in OLD14 else '',fmt(V[i])]+row['labels']
          for i,row in enumerate(ROWS)))
if __name__=='__main__':main()
