"""Exercise all nonempty classes, permutations, labels, transformations and invalid requests."""
from rewrite import *
from examples import special
from random import Random


def direct(es):
    fixed = [old.base.prev.bad[key] for key in old.base.FIXED]
    assert [set(old.cells(MASKS[w])) for w,u in es[19:]] == fixed
    residual = [set(old.cells(MASKS[w])) for w,u in es[:19]] + fixed[20:]
    return old.base.prev.verify_edges(residual)


def main():
    data = read('data/census.json')
    rng = Random(25124149)
    classes = indexed = chains = 0
    for pop in POPS:
        section = (data[pop]['union'] if pop in ('all','terminal')
                   else data['terminal']['sources'][pop])
        for m,d,n in section['by_minimum_and_spread']:
            classes += 1
            assert pair_count(pop,m,d)==n
            for j in sorted({0,n//2,n-1}):
                es = pair_at(pop,m,d,j)
                start,end = map(list,zip(*es))
                rng.shuffle(start)
                rng.shuffle(end)
                assert pair_rank(pop,start,end)==(m,d,j,es)
                indexed += 1
                selector = Chains(es)
                assert len(selector.s[0])==m+d+1 and all(selector.s[0][m:])
                assert not any(selector.s[0][:m])
                for length in {m,m+d,rng.randrange(m,m+d+1)}:
                    size = selector.size(length)
                    for k in sorted({0,rng.randrange(size),size-1}):
                        steps = selector.select(length,k)
                        assert selector.rank(steps)==k
                        chains += 1
    print("PASS",classes,"classes,",indexed,"permuted pair ranks,",chains,"history ranks")
    saved = {}
    for name in ('six','four','spread','terminal'):
        a,b,c = [read('examples/'+name+'_'+k+'.json') for k in ('short','long','rewrite')]
        es = special(name)
        assert replay(es,c['initial_steps'],c['moves'])==list(map(tuple,c['target_steps']))
        assert c['initial_steps']==a['steps'] and c['target_steps']==b['steps']
        for obj in (a,b):
            assert all(obj[k]==v for k,v in unpack(obj).items())
            assert {r['id'] for r in obj['records']}==set(obj['start'])|{t for s,t in obj['steps']}
            for r in obj['records']:
                assert r==record(r['id'])
                assert old.base.prev.violations(r['labels'])==frozenset(r['cells'])
        reverse = transform(b,a)
        assert reverse['maximum_block']<=4
        saved[name] = a
        print('PASS',name,'initial cover: 17, 204, search nodes',direct(es))
    # Extra chains on one interval per source and one per stratum of the union.
    trial = 0
    for box in list(BOXES) + [tuple((v,) for v in TOP[s]) for s in NAMES]:
        for trial_index in range(3):
            es = []
            for row in box:
                w = max(row) if trial_index==0 else rng.choice(row)
                u = rng.choice([v for v in CLOSED[w] if not LOW[v]])
                es.append((w,u))
            selector = Chains(es)
            lengths = [i for i,v in enumerate(selector.s[0]) if v]
            a = package('terminal',es,selector.select(lengths[0],0))
            b = package('terminal',es,selector.select(lengths[-1],selector.size(lengths[-1])-1))
            rng.shuffle(a['start'])
            rng.shuffle(b['end'])
            proof = transform(a,b)
            assert proof['maximum_block']<=4
            trial += 1
    print('PASS',trial,'additional end-to-end transformations')
    a = saved['four']
    es = special('four')
    s = Chains(es)
    bad = dict(a,steps=[(es[7][0],es[7][1])])
    requests = [lambda:pair_count('bad',0,0),lambda:pair_count('all',-1,1),
                lambda:pair_at('all',0,0,-1),lambda:pair_at('all',6,4,0),
                lambda:pair_at('terminal',0,0,1843200),
                lambda:s.select(3,1),lambda:s.select(2,0),lambda:s.select(3,-1),
                lambda:unpack(dict(a,start=a['start'][:-1])),
                lambda:unpack(dict(a,start=a['start'][:1]*65)),
                lambda:unpack(dict(a,end=a['start'])),
                lambda:unpack(dict(saved['six'],population='terminal')),
                lambda:unpack(bad),lambda:transform(a,saved['six']),
                lambda:replay(es,a['steps'],[change(0,'swap',a['steps'][:2],a['steps'][1::-1])]),
                lambda:replay(es,a['steps'],[change(0,999,a['steps'],a['steps'])])]
    for req in requests:
        try:
            req()
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid request accepted")
    print("PASS",len(requests),"invalid requests rejected")


if __name__=='__main__':
    main()
