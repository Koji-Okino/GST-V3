"""Index the five-pole assignments for further study. No new exclusions."""
import limit
import csv
import re
import sys
from collections import Counter
from pathlib import Path

root = Path(__file__).resolve().parents[1] / 'results'
order = 'ABFHIJLNOQZPSWV'
splits = set(order[:9])
mirror = dict(zip(order, 'BAFJLHIONPSQZVW'))
row = [0,2,1,3,5,4,8,9,6,7,11,10]

def reflect(flag, g, k, m):
    def swap(s):
        count = {mirror[y]:y+t for y,t in re.findall('([A-Z])(2?)',s)}
        return ''.join(y+count[y][1:] for y in order if y in count) or '-'
    f = '-' if flag == '-' else '/'.join(
        ','.join(map(str,sorted(row[int(x)] for x in t.split(',')))) for t in flag.split('/'))
    return f,swap(k),swap(g),swap(m)

def main():
    with (root/'cones.tsv').open(encoding='ascii',newline='') as inp:
        data = [tuple(a) for a in list(csv.reader(inp,delimiter='\t'))[1:]]
    ids = {a[:4]:n for n,a in enumerate(data,1)}
    assert len(ids)==len(data)==1161
    other = {n:ids[reflect(*t)] for t,n in ids.items()}
    assert all(other[other[n]]==n for n in other)
    assert len({min(n,j) for n,j in other.items()})==602
    chosen = [n for (f,g,k,m),n in ids.items() if set('FHJNO')<=set(m)]
    assert len(chosen)==154 and {other[n] for n in chosen}==set(chosen)
    reps = sorted({min(n,other[n]) for n in chosen})
    assert len(reps)==87 and sum(other[n]==n for n in reps)==20
    orbits = {r:i for i,r in enumerate(reps,1)}
    flags,supports,rays = set(),set(),set()
    finite = Counter()
    out = ['class_id\tcone_id\tmirror_id\torbit_size\tflag\tG\tK\tM\tray_ids']
    for n in sorted(chosen,key=lambda i:(min(i,other[i]),i)):
        f,g,k,m,seq = data[n-1]
        flags.add(f)
        supports.add((f,*(frozenset(t)&set(order)-set(skip)
                          for t,skip in zip((g,k,m),('P','Q','ZS')))))
        rays.update(map(int,seq.split(',')))
        finite[bool(set(g)&splits),bool(set(k)&splits)] += 1
        j=other[n]
        out.append('\t'.join(map(str,[orbits[min(n,j)],n,j,1+(n!=j),f,g,k,m,seq])))
    assert (len(flags),len(supports),len(rays))==(8,30,145)
    assert finite[False,False]==124
    G = {n for n in chosen if set('FHIJLN')<=set(data[n-1][1])}
    K = {n for n in chosen if set('FHIJLO')<=set(data[n-1][2])}
    assert len(G)==len(K)==6 and G.isdisjoint(K) and {other[n] for n in G}==K
    blob = ('\n'.join(out)+'\n').encode('ascii')
    if sys.argv[1:]==['--table']:
        sys.stdout.buffer.write(blob)
        return
    assert len(sys.argv)==1 and blob==(root/'common116.tsv').read_bytes()
    print('Supplementary index. All 1161 assignments form 602 reflection classes.')
    print('Five poles: 154 assignments, 87 classes (20 fixed, 67 pairs).')
    print('Flags 8, flag and tracked support pairs 30, distinct rays 145.')
    print('Empty split supports at both finite marks 124. Six-fold contact G 6, K 6, both 0.')
    print('No additional exclusion is inferred.')

if __name__=='__main__':
    main()
