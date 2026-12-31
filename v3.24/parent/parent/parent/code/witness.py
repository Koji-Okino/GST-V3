"""Extremal profile pairs and step-by-step distance certificates."""
from transform import *
from random import Random


def histories(name,system,pick=0,graded=False):
    digits=decode(system)
    if name not in ('I','II') or not 0<=pick<4:
        raise ValueError('Bad example')
    end={2:435,3:247,6:443 if name=='I' else 447,7:255 if graded else 302,
         9:465,11:259,12:49,14:287,15:93,16:45,17:72+pick//2,18:281+pick%2}
    es=tuple((w,end[i] if LOW[w] else w) for i,w in enumerate(TOP[name]))
    assert all(u in CLOSED[w] and not LOW[u] for w,u in es)
    parts=[]
    for i,e in enumerate(es):
        if i==7 and not graded:
            parts.append((B if code(digits)=='1111' else A,C))
        else:
            assert not switches(e) and STATS[e][1]==0
            dist,(x,y)=extremes(e)
            parts.append((paths(*e)[x],paths(*e)[y]))
    result=[]
    for t in range(2):
        events=[step for i in sorted(range(65),reverse=bool(t)) if i!=7
                for step in steps(parts[i][t])]
        mid=steps(parts[7][t])
        k=(0 if t==0 else len(mid)) if graded else (1 if t==0 else 6)
        events=mid[:k]+events+mid[k:]
        obj=dict(start=[a for a,b in es],end=[b for a,b in es],
                 steps=[list(v) for v in events],population=name)
        obj.update(parent.unpack(obj))
        result.append(obj)
    return result


@cache
def extremes(e):
    return diameter(graph(e,{}))


def check(first,second,n,name,graded=False):
    r=transform(first,second,n)
    base=1568 if name=='I' else 1301
    # II contributes 1,248 exchanges and 53 other bridges.
    expected=base+(14 if graded else 16+int(len(set(r['bits']))==1))
    assert r['optimal'] and r['lower']==r['upper']==expected
    assert r['swaps']==(1514 if name=='I' else 1248)
    return r


def main():
    for tag,bits,graded,name in [('standard','0000',False,'I'),('one_change','0001',False,'I'),
                                  ('ones','1111',False,'I'),('graded','0000',True,'I'),
                                  ('second','0001',False,'II')]:
        n=system_for(bits)
        a,b=histories(name,n,graded=graded)
        r=check(a,b,n,name,graded)
        if graded: assert fixed_ends(a,n)['diameter']==1582
        if tag!='one_change':
            for suffix,obj in [('start',a),('target',b)]:
                emit(f'examples/{tag}_{suffix}.json',obj)
        else:
            assert a==read('examples/standard_start.json') and b==read('examples/standard_target.json')
        emit(f'examples/{tag}_moves.json',r,True)
        print(tag,n,r['swaps'],r['bridges'],r['upper'])
    rng=Random(25124158)
    tally=Counter()
    for bits in product(range(2),repeat=4):
        d=decode(rng.randrange(TOTAL))
        d.update(dict(zip(CORE,bits)))
        n=encode(d)
        assert decode(n)==d
        for name in ('I','II'):
            for pick in range(4):
                a,b=histories(name,n,pick)
                rng.shuffle(a['start'])
                rng.shuffle(b['end'])
                r=check(a,b,n,name)
                tally[name,r['upper']]+=1
    print('PASS 128 extremal constructions',sorted(tally.items()))
    for j in (0,1,2,TOTAL-1,*[rng.randrange(TOTAL) for _ in range(1000)]):
        assert encode(decode(j))==j
    for i in VARIABLE:
        for k in range(len(MENU[i])):
            assert decode(encode({i:k}))[i]==k
    assert encode(dict(zip(BITS,(0,1,0,1,0,1))))<TOTAL
    tested=0
    for pop in ('all','terminal','I','II','III'):
        data=parent.read('data/census.json')
        table=data[pop]['union'] if pop in ('all','terminal') else data['terminal']['sources'][pop]
        for m,d,n in table['by_minimum_and_spread']:
            pair=parent.pair_at(pop,m,d,rng.randrange(n))
            c=parent.Chains(pair)
            def at(j):
                return dict(start=[a for a,b in pair],end=[b for a,b in pair],steps=c.select(j,rng.randrange(c.size(j))))
            a,b=at(m),at(m+d)
            r=transform(a,b,rng.randrange(TOTAL))
            if not d:
                assert r['upper']<=fixed_ends(a,r['system'])['diameter']
            tested+=1
    assert tested==601
    print('PASS 601 additional transformations, system rank tests and all variable digits')
    a,b=histories('I',0)
    es,inp=input_paths(a,b)
    events=inp[0][2]
    bad=[lambda:decode(-1),lambda:decode(TOTAL),lambda:decode(True),lambda:encode({403:2}),
         lambda:encode({0:0}),lambda:system_for('02'),lambda:fixed_ends(a,0),
         lambda:transform(a,histories('II',0)[1],0),
         lambda:transform(dict(a,steps=a['steps'][1:]),b,0),
         lambda:replay(es,events,[[-1,-1]],{}),lambda:replay(es,events,[[1,-1]],{}),
         lambda:replay(es,events,[[0,771,1]],{}),lambda:replay(es,events,[[0,403,0]],{}),
         lambda:replay(es,events,[[0,0,2]],{}),lambda:replay(es,events,[[0]],{})]
    for i,request in enumerate(bad):
        try: request()
        except ValueError: pass
        else: raise AssertionError(i)
    print('PASS',len(bad),'invalid requests rejected')


if __name__=='__main__':
    main()
