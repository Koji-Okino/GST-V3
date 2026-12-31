"""Explicit sharpness and range witnesses, with step-by-step rewrite certificates."""
from rewrite import *


def special(which):
    # Use III. Fix every unmentioned coordinate at its least-ID reduced choice.
    rows = IDEALS['III']
    es = []
    for i,row in enumerate(rows):
        t = min(x for x in row if not LOW[x])
        es.append((t,t))
    if which == 'six':
        w,u = min(e for e in PARTS if KIND[e] == 6 and e[0] in rows[6])
        es[6] = (w,u)
    else:
        w = ID[old.mask([6,18,19,27,43,49,63,64,69,73,78,109])]
        u = ID[old.mask([18,27,63,109])]
        assert w in rows[7] and KIND[w,u]==14
        es[7] = (w,u)
        if which != 'four':
            w = TOP['III'][6]
            candidates = [v for v in CLOSED[w] if STATS[w,v]==((3,2) if which=='spread' else (7,2))]
            assert len(candidates)==1
            es[6] = (w,candidates[0])
    return tuple(es)


def main():
    cases = dict(six=(2,[1,2]),four=(3,[1,9]),spread=(6,[40,980,7924,32886]),
                 terminal=(10,[600,29700,465410,1885455]))
    for name,(m,coeffs) in cases.items():
        es = special(name)
        pop = 'terminal' if name in ('terminal','four') else 'all'
        c = Chains(es)
        assert c.s[0] == [0]*m + coeffs
        first = package(pop,es,c.select(m,0))
        n = len(c.s[0])-1
        last = package(pop,es,c.select(n,c.size(n)-1))
        proof = transform(first,last)
        for tag,obj in [('short',first),('long',last),('rewrite',proof)]:
            emit('examples/'+name+'_'+tag+'.json',obj)
        print(name, first['pair_index'], proof['swaps'],proof['bridges'],proof['maximum_block'])
        if name == 'four':
            assert proof['maximum_block']==4
    print("PASS explicit examples")


if __name__ == '__main__':
    main()
