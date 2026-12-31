"""Generate all contact columns and adjacency lists used in this paper."""
import limit
import csv
from pathlib import Path
import sys
from contacts import system,dirs,order
from local import check2,inds

ROOT=Path(__file__).resolve().parents[1]
STAGES={'002222222':(320,60,45),'011222222':(3244,223,66),
        '012212222':(226,75,69),'012222212':(498,171,89),
        '012222221':(546,93,71)}

def reflect(w):
    return ''.join(w[i] for i in (1,0,2,5,6,3,4,8,7))

def words():
    with (ROOT/'data/remaining14.tsv').open(encoding='ascii') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    reps=set()
    motions=set()
    for r in rows:
        w=r['motion_'+order]
        assert sum(map(int,w))==14 and r['epsilon']==str(int(w[2]=='1'))
        assert r['full']==''.join(x for x,d in zip(order,w) if d=='2')
        rep=min(w,reflect(w))
        assert rep==r['representative']
        reps.add(rep)
        motions.add(w)
    assert len(rows)==len(motions)==17 and len(reps)==10
    assert {reflect(w) for w in motions}==motions
    assert {r for r in reps if r[0]=='0'}==set(STAGES)
    assert {r for r in reps if r[:3]=='111'}=={'111212222','111222212'}
    return rows

def run(folder):
    folder.mkdir()
    rows=words()
    with (folder/'columns.tsv').open('w',newline='',encoding='ascii') as fp:
        writer=csv.writer(fp,delimiter='\t',lineterminator='\n')
        writer.writerow(('word','index','positive_contacts','neighbours'))
        for w in STAGES:
            s=system(w)
            R,peak,_=dirs(s)
            L,ca=check2(s,R,False)
            P,cb=check2(s,L,True)
            V=list(P.values())
            assert V==sorted(V)
            assert (len(R),len(L),len(P))==STAGES[w]
            print(w,'equations',len(s['eq']),'peak',peak,'stages',*STAGES[w],flush=True)
            for i,v in enumerate(V):
                contacts=' '.join(f'{c[0]}{y}:{a}' for (c,y),a in zip(s['key'],v) if a)
                writer.writerow((w,i,contacts,' '.join(map(str,inds(s['adj'][i])))))
    with (folder/'remaining14.tsv').open('w',newline='',encoding='ascii') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        for r in rows:
            if r['representative']=='112222211':
                writer.writerow(r)
    out={r['motion_'+order] for r in rows if r['representative']=='112222211'}
    assert out=={'112222211'}
    print('Conditional on the exclusions in the paper, 17 ->',len(out),'word (112222211).')

if __name__=='__main__':run(Path(sys.argv[1]))
