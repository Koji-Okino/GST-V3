"""Independent subset checks, endpoint predicate, and census arithmetic."""
from base import *
import csv,sys
from itertools import permutations

def canonical(k, S):
    """Canonical form of a mask family under permutations of matrix indices."""
    # Every relabeling preserves the multiset of sizes of masks containing
    # an index. Order by this invariant, then try every order inside ties.
    groups = defaultdict(list)
    for i in range(k):
        key = tuple(sorted(m.bit_count() for m in S if m & (1 << i)))
        groups[key].append(i)
    def image(parts):
        p = sum(parts, ())
        return tuple(sorted(sum(((m >> i) & 1) << j for j,i in enumerate(p)) for m in S))
    orders = [permutations(groups[key]) for key in sorted(groups)]
    return k, min(image(parts) for parts in product(*orders))


def census(d):
    rows=[{k:int(v) for k,v in r.items()} for r in csv.DictReader((d/'table.csv').open())]
    bycase={(r['upper'],r['lower'],r['h']):r for r in rows}
    assert len(bycase)==len(rows)
    cases=set()
    for u,v in pairs:
        T=paths(u,v)
        H=[len(t)-1 for t in T]
        if len(set(H))<2:continue
        for h in set(H)|{0}:
            cases.add((u,v,h))
            r=bycase[u,v,h]
            assert r['settings']==prod(len(var[i]) for i in active(u,v))
            assert (r['paths'],r['height'])==(len(T),max(H))
            bins=[r['size'+str(i)] for i in range(1,10)]
            assert r['all']==bins[0]
            assert r['pairs_only']+r['has_triple']==sum(bins[1:])
            assert sum(bins)==sum(x>=h for x in H)**2
            assert r['matrices']==sum((i+1)*n for i,n in enumerate(bins))
            assert r['cells']==sum(x+1 for x in H if x>=h)**2
    assert cases==set(bycase)
    # Recheck every signature without a subset recurrence. Treat each
    # matrix index as a separate test for containment of the whole subset.
    freq=Counter()
    classes={}
    labeled=set()
    for line in (d/'masks.txt').read_text().splitlines():
        n,k,claim,*S=map(int,line.split())
        assert sorted(set(S))==S and all(0<x<2**k-1 for x in S)
        sets=[{i for i,x in enumerate(S) if (x>>b)&1} for b in range(k)]
        def ok(Y):return any(Y<=Z for Z in sets)
        minimal=set()
        for size in range(2,len(S)+1):
            for I in combinations(range(len(S)),size):
                Y=set(I)
                if not ok(Y) and all(ok(Y-{i}) for i in Y):
                    minimal.add(size)
        assert minimal=={0:set(),2:{2},3:{2,3}}[claim]
        freq[claim]+=n
        key=canonical(k,S)
        assert classes.setdefault(key,claim)==claim
        labeled.add((k,tuple(S)))
    assert (len(labeled),len(classes))==(243,91)
    print('PASS attaining sets:',len(labeled),'indexed families,',len(classes),'up to relabeling')
    assert [freq[i] for i in (0,2,3)]==[sum(x[k] for x in rows) for k in ('all','pairs_only','has_triple')]
    print('PASS signature subsets rechecked by containment', sorted(freq.items()))
    exceptional={(571,v) for v in (530,497,489,479,443)}
    summary={}
    for fixed in (True,False):
        A=[r for r in rows if bool(r['h'])==fixed]
        def sumrow(R,w=False):
            def total(k):return sum(x[k]*(x['settings'] if w else 1) for x in R)
            bins=[total('size'+str(i)) for i in range(1,10)]
            return dict(cases=sum(bins),universal=total('all'),pair_only=total('pairs_only'),
                 triple=total('has_triple'),entries=total('cells'),matrices=total('matrices'),
                 size_counts=bins,maximum_nontrivial_masks=max(x['max_types'] for x in R))
        counts=sumrow(A)
        key='fixed' if fixed else 'free'
        assert {(x['upper'],x['lower']) for x in A if x['has_triple']}==exceptional
        assert len({(x['upper'],x['lower']) for x in A if x['pairs_only']})==(5 if fixed else 89)
        if fixed:assert {(x['upper'],x['lower']) for x in A if x['pairs_only']}==exceptional
        summary[key]=dict(total=counts,with_settings=sumrow(A,True),
             heights={j:sumrow([r for r in A if r['height']==j]) for j in range(3,10)})
        print('PASS',key,counts)
    assert summary['fixed']['total']['size_counts'][:4]==[856533,231367,109152,73386]
    assert summary['free']['total']['size_counts']==[56267,279025,40277,64269,23130,68586,11488,2810,26491]
    # A path-local predicate tested against the entire ordered relation.
    observed=defaultdict(set)
    for line in (d/'square.txt').read_text().splitlines():
        u,v,p,q=map(int,line.split())
        assert (p,q) not in observed[u,v]
        observed[u,v].add((p,q))
    assert set(observed)==exceptional
    squares={}
    for u,v in sorted(exceptional,reverse=True):
        T=paths(u,v)
        size=max(map(len,T))
        S=[i for i,t in enumerate(T) if len(t)==size and
           ((t[1]==557 and not {550,514}.intersection(t)) or
            (t[1]==570 and {550,514}.intersection(t)))]
        assert observed[u,v]==set(product(S,S))
        assert len(S)**2==bycase[u,v,min(map(len,T))-1]['has_triple']
        squares[v]=S
    print('PASS minimum-length squares',[(k,len(v)) for k,v in squares.items()])
    summary['square_paths']=squares
    (d/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')

if __name__=='__main__':census(Path(sys.argv[1]))
