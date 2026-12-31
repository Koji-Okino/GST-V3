"""The two interpolation exclusions after removing HN and JO."""
import limit
from pathlib import Path
from collections import Counter
import sys
root=Path(__file__).resolve().parents[1]
order='ABFHIJLNO'
rows=['epsilon\tmotion_'+order+'\tfull\tresult']
totals=Counter()
for line in (root/'results/motion.tsv').read_text().splitlines()[1:]:
    flag,word,kind,full=line.split('\t')
    if kind!='free':continue
    ep=int(flag)
    m=dict(zip(order,map(int,word)))
    assert full==''.join(x for x in order if m[x]==2)
    assert not any(set(pair)<=set(full) for pair in ('HN','JO'))
    why='retained'
    for a,i,o,j,l in ('AIOJL','BLNHI'):
        if ep and m[a]==1 and m[i]==m[o]==0:
            why='double-'+a
            break
        if not ep and not m['F'] and len(full)==3 and m[a]:
            length=1+sum(2-m[x] for x in (i,o,j,l))
            if length>=4 and any(m[x]==1 for x in (i,o,j,l)):
                why='fixed-'+a
                break
    if why=='retained':
        totals[ep,len(full)]+=1
    rows.append('\t'.join([flag,word,full,why]))
assert totals=={(0,4):77,(0,3):20,(0,5):4,(1,3):28,(1,4):12},totals
assert len(rows)==152
assert all(not (r.split('\t')[1][2]=='0' and len(r.split('\t')[2])==3)
           for r in rows[1:] if r.endswith('retained'))
print('Counts by (moving double, full labels):',sorted(totals.items()))
print('After center exclusions: 109+42. After interpolation: 101+40.')
Path(sys.argv[1]).write_bytes(('\n'.join(rows)+'\n').encode('ascii'))
