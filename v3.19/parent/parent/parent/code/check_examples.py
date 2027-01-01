"""Evaluate every status witness and sample annotated covers. No SAT solver."""
from select_cover import *
from random import Random
from verify_counts import minima
def direct(a,L):
    assert len(a)==len(set(a))==45 and all(type(v) is int and 0<=v<1<<L for v in a)
    out=[]
    for j,c in enumerate(cells):
        b=(len(c)-1).bit_length()
        if len({a[i]%(1<<b) for i in c})<len(c):out.append(j)
    return out

def main():
    exe=sys.argv[1]
    rows=load('examples/patterns.json')
    assert [v['status'] for v in rows]==[k for k,a,n in C['repair_table'] if n]
    oldrows=[old.OLD[j] for j in E['old_ids_retained']]
    retained=[set(direct(v['labels'],v['bits'])) for v in oldrows]
    mapping=[next(i for i in P['possible'] if V[i]<=bad) for bad in retained]
    assert len(set(mapping))==65
    assert all(sum(V[i]<=bad for i in P['possible'])==1 for bad in retained)
    examples={}
    for v in rows:
        bad=direct(v['labels'],6)
        assert bad==v['violations'] and Q.isdisjoint(bad)
        assert [int(i not in bad)+2*int(j not in bad) for i,j in pairs]==v['status']
        opts=[j for j in P['possible'] if V[j]<=set(bad)]
        assert opts==v['reductions'] and len(opts)==2**v['status'].count(0)
        for j in opts:assert old.rank(mapping+[j]) in E['reduced_indices']
        k,solutions,_=minima(retained[21:]+[bad])
        assert k==17 and {frozenset(old.I.union(q)) for q in solutions}==set(map(frozenset,old.F))
        examples.setdefault(len(opts),v)
    print('PASS 24 status witnesses including 1, 2, 4 and 8 reductions, direct hitting sets',flush=True)
    assert len(examples)==4
    rng=Random(316)
    n=m=0
    for L in (6,7,8):
        N=total(L)
        indexes=[0,N-1,N//2,rng.randrange(N)]
        for j in indexes:
            x=cover(exe,L,j)
            data=x['records']
            assert len(data)==66-int(L==6)
            for row in data:assert set(direct(row['labels'],L))==V[row['id']]
            chosen=[r['id'] for r in data]
            assert sorted(chosen+([20] if L==6 else []))==old.unrank(x['v315_profile'])
            assert all(any(not q&V[t] for t in chosen) for q in old.TESTS)
            if j==0:assert x['v315_profile']==0
            if j==N-1:assert x['v315_profile']==2288053247
            if j==N//2:emit('examples/width'+str(L)+'.json',x)
            n+=1
        K=C['repair_total']*(1<<(45*(L-6)))
        for j in (0,K-1,rng.randrange(K)):
            x=repair(exe,L,j)
            assert not Q.intersection(direct(x['added_labels'],L))
            assert len(x['retained_v313_ids'])==65-int(L==6)
            m+=1
        for fn,sz in ((cover,N),(repair,K)):
            for j in (-1,sz):
                try:fn(exe,L,j)
                except ValueError:pass
                else:raise AssertionError('accepted index outside range')
    print('PASS',n,'indexed covers,',m,'repairs, 12 invalid indices')
if __name__=='__main__':main()
