"""Real sign obstruction for four labels carrying no internal residual edge."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations

root = Path(__file__).resolve().parents[1]
labels = '12345'
edges = [''.join(e) for e in combinations(labels,2)]


def inspect(line):
    n,A,E,p,status,multiplicities = line.split('\t')
    w = dict(zip(list(labels)+edges,map(int,p),strict=True))
    assert sum(w[i] for i in labels)==int(A)
    assert 7*int(n)-3*sum(w.values())==6
    e = {a:int(n)-sum(d for b,d in w.items() if len(set(a)&set(b))!=1)
         for a in edges}
    assert list(e.values())==list(map(int,multiplicities.split(',')))
    assert min(e.values())>=0 and sum(e.values())==int(E)
    for h in labels:
        if any(d and h not in s for s,d in e.items()):
            continue
        a,b,c,d = labels.replace(h,'')
        pairs = [(a+b,c+d),(a+c,b+d),(a+d,b+c)]
        assert len({w[i]+w[j] for i,j in pairs})==1
        if all(w[i]%2 or w[j]%2 for i,j in pairs):
            return h
    return None


def encode(lines):
    return ('\n'.join(lines)+'\n').encode('ascii')


def main(folder):
    raw = (root/'data/gap188.tsv').read_bytes()
    assert sha256(raw).hexdigest()=='1aee348b18d3b1c60cc7bffa3af736a7c86cdfde207af2591ddbcf2af3abfd3c'
    header,*rows = raw.decode('ascii').splitlines()
    assert len(rows)==len(set(rows))==404
    assert encode([header]+[r for r in rows if r.split('\t')[2]=='8'])==(root/'data/boundary188.tsv').read_bytes()
    keep,removed,boundary = [header],['row188\tomitted\t'+header],[header]
    counts = Counter()
    for k,row in enumerate(rows,1):
        h = inspect(row)
        n,A,E,p,*_ = row.split('\t')
        if h:
            print('Excluded',k,p,'omit',h)
            removed.append(f'{k}\t{h}\t{row}')
        else:
            keep.append(row)
            counts[int(n),int(E)]+=1
            if E=='8':
                boundary.append(row)
    assert [int(r.split()[0]) for r in removed[1:]]==[1,5,83,147,191]
    assert counts=={(12,8):52,(12,10):56,(12,12):78,(15,10):165,(15,12):48}
    print('Retained',len(keep)-1,'residual degree eight',len(boundary)-1)
    if folder is not None:
        folder.mkdir(parents=True,exist_ok=True)
    for name,table in [('gap189',keep),('excluded189',removed),('boundary189',boundary)]:
        file = name+'.tsv'
        if folder is not None:
            (folder/file).write_bytes(encode(table))
        else:
            assert (root/'results'/file).read_bytes()==encode(table)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,help='regenerate all three profile tables')
    main(parser.parse_args().out)
