"""Check the linear conditions for stationary A. All arithmetic is integral."""
from graph import ROOT, STAGES, order, system, inds
from contacts import planes, res
from local import span
import csv, sys
from itertools import product
import markN

def read(path):
    out={w:(system(w),[]) for w in STAGES}
    for s,V in out.values():s['adj']=[]
    with path.open(encoding='ascii') as fp:
        for row in csv.DictReader(fp,delimiter='\t'):
            s,V=out[row['word']]
            u=[0]*len(s['key'])
            for item in row['positive_contacts'].split():
                pair,t=item.split(':')
                k=s['key'].index((pair[0]+'1',pair[1]))
                assert u[k]==0 and int(t)>0
                u[k]=int(t)
            assert len(V)==int(row['index'])
            V.append(tuple(u))
            s['adj'].append(sum(1<<i for i in map(int,row['neighbours'].split())))
    for w,(s,V) in out.items():
        assert len(V)==STAGES[w][-1] and V==sorted(set(V))
        for i,b in enumerate(s['adj']):
            assert b>>i&1 and all(s['adj'][j]>>i&1 for j in inds(b))
    return out

def equal_case():
    # Relax all quadratic capacities to 2. For a square, use multiplicity.
    labels='BFHIJLNOQZPSWV'
    ranges=[range(int(y in 'IL'),3 if y in 'FHIJLNO' else 2) for y in labels]
    incidence=[[labels.index(y) for y in p+r if y in labels] for p,r in zip(planes,res)]
    tested=0
    for n in product(*ranges):
        tested+=1
        a=[int('G' in p)+sum(n[k] for k in row) for row,p in zip(incidence,planes)]
        assert any(span(sum(1<<j for j,h in enumerate(a) if h>q))>>i&1 for i,q in enumerate(a)),n
    assert tested==124416
    print('Equal orders: enumerated',tested,'tuples with I,L positive. None survives.')

def check(s,V):
    w=s['word']
    def val(i,r):
        return sum(x*y for x,y in zip(V[i],r,strict=True))
    def x(i,y):return val(i,s['x'][y])
    def g(i,y):return val(i,s['u']('G1',y))
    def neighbours(A):return {j for i in A for j in inds(s['adj'][i])}
    def uniform(i):return len({val(i,r) for r in s['top']})==1
    active={i for i in range(len(V)) if g(i,'L')}
    if w=='012222212':
        assert markN.verify(s,V)
        print(w,'GL',len(active),'markN passed')
        return
    special={28,29,30,31,34} if w=='011222222' else set()
    standard={i for i in active if not uniform(i)}-special
    equal=active-special-standard
    assert standard=={'002222222':{15,16,17,24},'011222222':{32,33,35,36},
                     '012212222':{35,36,37,38},'012222221':set(range(35,41))}[w]
    assert special<=active
    for i in neighbours(standard):
        assert all(x(i,y)==0 for y in order if y!='L')
        assert x(i,'L')+x(i,'Z')==0
        assert x(i,'L')>=int(i in standard)
    if special:
        assert neighbours(special)==special
        for i in special:
            assert all(g(i,y)>0 for y in 'FHIJLZS')
            assert all(g(i,y)==0 for y in 'BNO')
            assert all(x(i,y)==0 for y in 'AFHQP')
            assert x(i,'I')==x(i,'B')==x(i,'L')+x(i,'Z')
            assert x(i,'J')+x(i,'L')==x(i,'O')>0
    assert all(g(i,'I')>0 for i in equal)
    assert all(uniform(i) for i in neighbours(equal)-special-standard)
    if w=='002222222':
        assert {i for i in range(len(V)) if g(i,'F')}==standard
    print(w,'GL',len(active),'L-pole',sorted(standard),'square',sorted(special),'equal',sorted(equal))

if __name__=='__main__':
    equal_case()
    for s,V in read((ROOT/'results/columns.tsv') if len(sys.argv)==1 else __import__('pathlib').Path(sys.argv[1])).values():
        check(s,V)
