"""Check the closed two-class description, exchange distances and all catalogues."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
from itertools import combinations,product
from collections import Counter
from tables import read,extensions,ROOT,check_file,witnesses
from family import family
import json,sys,csv,io

K={11,12,13,38,61,62,66,79,96}
P=[(2,15),(2,60),(15,60),(60,101),(60,110)]
Q=[(4,71),(17,71),(26,71),(4,26),(17,26)]
R=[(64,116),(78,116),(78,113)]

def classes():
    A=set();B=set()
    for i,j,a,b,c in product(range(5),range(5),(3,16),(10,21),(113,116)):
        if i>=3 and j>=3:continue
        A.add(frozenset(K|{18,a,b,c}|set(P[i])|set(Q[j])))
    for p,q,b,r in product(P[1:3],Q[:3],(10,21),R):
        B.add(frozenset(K|{109,b}|set(p)|set(q)|set(r)))
    return A,B

def distances(G,s):
    queue=[s];d={s:0}
    for i in queue:
        for j in G[i]:
            if j not in d:d[j]=1+d[i];queue.append(j)
    return d

def store_csv(name,lines):
    out=io.StringIO()
    csv.writer(out,lineterminator='\n').writerows(lines)
    data=out.getvalue().encode('utf-8')
    path=ROOT/'evidence'/name
    if sys.argv[1:]==['--write-evidence']:path.write_bytes(data)
    else:assert path.read_bytes()==data
    print(('WROTE' if sys.argv[1:] else 'PASS'),name)

def verify():
    I,W=witnesses()
    states,cells,names=family()
    A,B=classes();ext=extensions()
    assert (len(A),len(B))==(168,36) and not A&B and A|B==set(ext)
    assert set.intersection(*map(set,ext))==K
    assert len(set.union(*map(set,ext)))==28
    G=[set() for _ in ext];H=[set() for _ in ext]
    links=Counter();profiles=Counter();cross=Counter()
    rows=[['id','component','extension_ids','six_bit_ids','arbitrary_length_ids']]
    join=lambda x:' '.join(map(str,sorted(x)))
    for i,x in enumerate(ext):
        assert len(x|I)==38 and 139 in I
        rows.append([i,'A' if x in A else 'B',join(x),join((I|x)-{139}),join(I|x)])
        prof=tuple(sum(1 for j in I|x if (len(cells[j])-1).bit_length()==k) for k in range(1,7))
        profiles[','.join(map(str,prof))]+=1
        for j in range(i):
            y=ext[j];d=len(x-y)
            if d==1:
                assert (x in A)==(y in A)
                G[i].add(j);G[j].add(i)
                links['A' if x in A else 'B']+=1
            if d<=2:H[i].add(j);H[j].add(i)
            if (x in A)!=(y in A):cross[d]+=1
    assert cross[2]==72 and sum(cross.values())==168*36
    ecc={'A':Counter(),'B':Counter()};both=Counter()
    for i,x in enumerate(ext):
        cls='A' if x in A else 'B'
        d1=distances(G,i);d2=distances(H,i)
        assert {ext[j] for j in d1}==(A if x in A else B)
        ecc[cls][max(d1.values())]+=1
        if cls=='B':
            assert len([j for j in H[i] if ext[j] in A])==2
        for j,y in enumerate(ext):
            if j in d1:assert d1[j]==len(x-y)
            assert d2[j]==(len(x-y)+1)//2
            if i<j:both[d2[j]]+=1
    store_csv('catalogue.csv',rows)
    freq=[['cell_id','name','beta','in_38','in_37','in_A38','in_B38']]
    for j in range(140):
        a=sum(j in x|I for x in A);b=sum(j in x|I for x in B)
        freq.append([j,'X' if j==139 else names[j],(len(cells[j])-1).bit_length(),a+b,0 if j==139 else a+b,a,b])
    assert sum(row[3]==204 for row in freq[1:])==30
    assert sum(row[3]==0 for row in freq[1:])==91
    store_csv('cell_frequencies.csv',freq)
    assert sum(both.values())==20706
    return dict(shared_38=sorted(I|K),variable=sorted(set.union(*map(set,ext))-K),
                absent=91,sizes=[len(A),len(B)],one_exchange_edges=dict(links),
                eccentricities=ecc,cross_differences=cross,two_exchange_distances=both,
                beta_profiles_38=profiles,checked_pairs=sum(both.values()),
                v312_example_id=[i for i,x in enumerate(ext) if x|I==set(read('upstream/optimal_core.json')['core'])][0])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    result=verify()
    check_file('structure_results.json',result)
    print(json.dumps(result,sort_keys=True))
