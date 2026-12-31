"""Supplementary check of Theorem 1 on two fixed chain positions.

This is an auxiliary shuffle model. It does not count new GST backgrounds.
All distances come from the three-position graph. The expected values use
the local data only after direct searches are complete.
"""
from check import paths, segments, rules, read, root
from math import comb
from pathlib import Path
import io,os,subprocess,tempfile
if not __debug__: raise RuntimeError("Enable assertions")
P=paths(584,443)
assert len(P)==10
source=io.StringIO()
for z in (0,1):
    edges=segments(P,rules({767:z}))
    print(*[len(p)-1 for p in P],len(edges),file=source)
    for (i,j),abc in edges.items():
        print(i,j,*abc,file=source)
with tempfile.TemporaryDirectory() as temp:
    binary=Path(temp)/'two_chains'
    subprocess.run([os.getenv('CXX','g++'),'-std=c++17','-O3',
                    str(root/'validation/two_chains.cpp'),'-o',binary],check=True)
    lines=subprocess.check_output([binary],input=source.getvalue().encode()).splitlines()
data=read('data/focal.json')['digits']
distances=0
maxima=0
remaining={(z,i,j) for z in (0,1) for i in range(1,3) for j in range(i,5-i)}
for line in lines:
    z,i,j,n,*answers=map(int,line.split())
    remaining.remove((z,i,j))
    m=i+j
    assert n==comb(m,i)*sum(comb(m+len(p)-1,m) for p in P)
    expected=[i*j+min(7*m+t['d'],6*m+t['r']) for t in data[z]['pairs']]
    assert len(answers)==55 and answers==expected
    maxima+=len(answers)
    distances+=n*n
    print('PASS digit',z,'lengths',i,j,'states',n,'conditional maxima',len(answers))
assert not remaining and maxima==440 and distances==921301920
print('PASS two-chain model',maxima,'conditional maxima from',distances,'ordered distances')
