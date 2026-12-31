"""Build and replay complete histories for Theorem 5, using zero rule digits."""
import argparse
from example import (T, E, P, Q, walks, cut, cap, query, exact, triple_word)
from base import (ROOT, src, below, paths, kind, default, combinations, Counter,
                  Path, json, load)

# Each column gives the cut occupied just before a substitution. At a tie
# the groups take their final order C,A,B. Columns omit the last free moves.
SCHEDULE = {
    4: ((0,0,0,3), (3,3,3,3), (3,3,3,3)),
    9: ((0,)*9, (1,1,1,1,3,4,4,4,5), (1,1,1,1,1,1,1,2,2)),
    11: ((0,)*10+(3,), (1,1,1,1,3,4,4,4,5,5,4), (0,)*11)
}

def maximize(a,b,c):
    # Reserve exactly c steps for C. Only the A/B boundary may split a record.
    reserve = {6:[12,16], 7:[7], 8:[12,16,18]}[c]
    order = [7,17,15,2,3,14,18,12,16]
    rest = [i for i in order if i not in reserve]
    assert sum(cap[i] for i in reserve)==c and sum(cap[i] for i in rest)>=a+b
    obj = query(a+b,0,c,[rest,[],reserve])
    all_steps = [i for i in obj['first'] if i!=6]
    A,B,C = all_steps[:a], all_steps[a:a+b], all_steps[a+b:]
    obj['first'] = A+[6]+B+[6,6]+C+[6,6]
    obj['second'] = [6,6]+C+[6,6]+A+[6]+B
    return obj

def background(word):
    u = 0
    out = {}
    for x in word:
        if x[0]==6:
            u += 1
        else:
            assert x not in out
            out[x] = u
    return out

def check_input(obj,abc):
    assert obj['ideal']=='III' and obj['digits']=={}
    assert obj['intervals']['6']==[571,530,P,Q]
    for i,(u,v,p,q) in obj['intervals'].items():
        assert (u,v) in below(src['III'][int(i)])
        if i!='6':
            assert p==q==0 and kind(u,v)=='D'
        for side,j in zip(['first','second'],[p,q]):
            assert obj[side].count(int(i))==len(paths(u,v)[j])-1
    first,last = (triple_word(obj,t) for t in (0,1))
    X,Y = map(background,(first,last))
    assert X.keys()==Y.keys()
    groups = [[x for x in X if (X[x],Y[x])==e] for e in cut]
    assert tuple(map(len,groups))==tuple(abc)
    A,B,C = groups
    assert list(X)==A+B+C and list(Y)==C+A+B
    assert not {x[0] for x in C}.intersection(x[0] for x in A+B)
    assert sum(list(Y).index(x)>list(Y).index(y) for x,y in combinations(X,2))==exact(*abc)[0]
    return first,last,groups

def build(obj,abc):
    a,b,c = abc
    # Prefer the four-substitution walk on a tie. The three-move walk
    # cannot be strictly better here since a >= 1.
    _,n = min((4+b,4),(9+a,9),(11+2*c,11))
    w = next(w for w in walks if len(w)==n+1)
    first,last,groups = check_input(obj,abc)
    word = list(first)
    ops = []
    def arrange(target):
        for i,x in enumerate(target):
            j = word.index(x,i)
            while j>i:
                assert word[j][0]!=word[j-1][0]
                ops.append(j-1)
                word[j-1],word[j] = word[j],word[j-1]
                j -= 1
        assert word==list(target)
    for p,q,cuts in zip(w[:-1],w[1:],zip(*SCHEDULE[n]),strict=True):
        t = T[p]
        target = []
        for j in range(len(t)):
            for g in (2,0,1):
                if cuts[g]==j:
                    target.extend(groups[g])
            if j+1<len(t):
                target.append((6,t[j],t[j+1]))
        arrange(target)
        l,r,s = E[p,q]
        i = [j for j,x in enumerate(word) if x[0]==6][l]
        assert word[i:i+r-l]==[(6,t[j],t[j+1]) for j in range(l,r)]
        ops.append([i,r-l])
        word[i:i+r-l] = [(6,T[q][j],T[q][j+1]) for j in range(l,s)]
    arrange(last)
    assert sum(isinstance(z,list) for z in ops)==n
    K,L,d = exact(a,b,c)
    assert len(ops)==d
    return dict(multiplicities=abc,K=K,L=L,d=d,input=obj,moves=ops)

def replay(row):
    # No walk, cut update or schedule is used. Check the step triples
    # directly against the selected rules and the two supplied words.
    abc = row['multiplicities']
    assert (row['K'],row['L'],row['d'])==exact(*abc)
    first,last,_ = check_input(row['input'],abc)
    word = list(first)
    inv = 0
    for op in row['moves']:
        if isinstance(op,int):
            i = op
            assert 0<=i<len(word)-1 and word[i][0]!=word[i+1][0]
            inv += int(6 not in (word[i][0],word[i+1][0]))
            word[i],word[i+1] = word[i+1],word[i]
        else:
            i,n = op
            assert 2<=n<=4 and 0<=i<=len(word)-n
            block = word[i:i+n]
            assert all(x[0]==6 for x in block)
            assert all(x[2]==y[1] for x,y in zip(block,block[1:]))
            alt = default[(block[0][1],)+tuple(x[2] for x in block)]
            word[i:i+n] = [(6,x,y) for x,y in zip(alt,alt[1:])]
    assert tuple(word)==last and len(row['moves'])==row['d'] and inv==row['K']

def generate():
    for i,n in cap.items():
        lengths = {len(paths(u,v)[0])-1 for u,v in below(src['III'][i]) if kind(u,v)=='D'}
        assert lengths==set(range(n+1))
    candidates = []
    for a in range(42):
        for b in range(42-a):
            for c in range(42-a-b):
                K,L,d = exact(a,b,c)
                assert d-L<=19
                assert (d-L==19)==(a>=14 and b>=19 and c>=6)
                if d-L==19:
                    candidates.append((a,b,c))
    assert Counter(map(sum,candidates))=={39:1,40:3,41:6}
    rows = {}
    for m in range(1,14):
        obj = query(m,m,m,[[7,17],[15,2],[3,12,14,16,18]])
        rows['equal%02d'%m] = build(obj,(m,m,m))
    for abc in candidates:
        rows['gap%02d_%02d_%02d'%abc] = build(maximize(*abc),abc)
    for key,name in [('equal01','equal1'),('equal13','equal13'),('gap14_19_06','gap19')]:
        assert rows[key]['input']==load('examples/'+name+'.json')
    for row in rows.values():
        replay(row)
    return rows

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--output',type=Path,help='write regenerated route data to a temporary file')
    group.add_argument('--export',type=Path,help='create a new directory with all 23 solver inputs')
    args = parser.parse_args()
    rows = generate()
    data = (json.dumps(rows,sort_keys=True,separators=(',',':'))+'\n').encode()
    if args.output:
        with args.output.open('xb') as f:
            f.write(data)
    else:
        assert data==(ROOT/'results/routes.json').read_bytes()
    if args.export:
        args.export.mkdir()
        for key,row in sorted(rows.items()):
            (args.export/(key+'.json')).write_text(json.dumps(row['input'])+'\n')
    print('PASS 10 maximizing triples (1, 3, 6 at sizes 39, 40, 41), 13 equal triples,',
           sum(len(row['moves']) for row in rows.values()),'moves replayed')

if __name__=='__main__':
    main()
