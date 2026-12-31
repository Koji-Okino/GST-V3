"""Test local linear inequalities for every refined column of each ten-root survivor."""
import limit
import csv
import sys
from pathlib import Path
from linear import LINEAR, ORDER, P, ROOT, marks, refine
from marks import E, dot

G = ('G','I','H','B','N','AJKNO')
K = ('K','L','J','A','O','BGHNO')
EXPECTED = {
    '110222200':(0,G,43,2,2), '112212100':(0,G,125,12,0),
    '011212201':(1,G,251,6,0), '101222110':(1,K,169,6,0),
    '111212200':(1,K,118,16,1), '111222100':(1,G,117,12,0),
}

def incidence(row):
    return ''.join(x for x in E if dot(E[x],row)==0)

for a,b,j,k,t in [((0,0,0,1),(0,-1,1,0),0,3,G[-1]),
                  ((0,0,1,0),(-1,0,0,1),1,4,K[-1])]:
    assert [incidence(r) for r in (a,b,tuple(x+y for x,y in zip(a,b)))]==[P[j],P[k],t]
    assert ''.join(x for x in P[j] if x in P[k]) in ('AJO','BHN')

def main():
    assert len(sys.argv) <= 2
    inp = (ROOT/'results/remaining6.tsv').read_text('ascii').splitlines()
    result=['epsilon\tmotion_'+ORDER+'\tS\tY\tZ\tC\tD\tT\tcolumns\tpositive_contact\tpositive_gap']
    rows=list(csv.DictReader(inp,delimiter='\t'))
    assert [r['motion_'+ORDER] for r in rows]==list(EXPECTED)
    total=0
    for row in rows:
        w=row['motion_'+ORDER]
        e,side,count,contacts,gaps=EXPECTED[w]
        s,y,z,c,d,t=side
        assert row['decision']=='retained' and int(row['epsilon'])==e
        m=dict(zip(ORDER,map(int,w),strict=True))
        assert m[y]>0 and m[z]==2 and m[c]==1 and m[d]==0
        assert row['full']==''.join(x for x in ORDER if m[x]==2)
        labels,roots,quota=marks(e,w)
        rays=refine(labels,roots,quota)
        assert len(rays)==int(row['columns'])==count
        positive=gap=0
        for v in rays:
            assert v[:4]==(0,0,0,0)
            def u(mark,label):
                return v[4+roots.index(mark+'1')*len(labels)+labels.index(label)]
            delta=-v[-len(LINEAR)+LINEAR.index(t)]
            assert 0 <= u(s,y) <= min(u(s,z),2*u(s,c))
            assert 0 <= delta <= u('M',c)
            positive+=int(u(s,y)>0)
            gap+=int(delta>0)
        assert (positive,gap)==(contacts,gaps)
        total+=count
        result.append('\t'.join(map(str,(e,w,*side,count,positive,gap))))
        print(w,s,count,positive,gap)
    assert total==823
    data=('\n'.join(result)+'\n').encode('ascii')
    if len(sys.argv)==2:
        Path(sys.argv[1]).write_bytes(data)
    else:
        assert (ROOT/'results/contact.tsv').read_bytes()==data
    print('All inequalities and four equalities verified on',total,'columns.')
if __name__=='__main__':
    main()
