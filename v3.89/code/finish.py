"""Evaluate the remaining necessary conditions in the order of the paper."""
from collections import Counter
from pathlib import Path
from check_logs import ROOT,check
from wronskian import accepts,rules,SPLITS,EDGES
DATA=ROOT/'data'
SPECIAL='111100021122223'

def parse(path):
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            p=line[1:]
        else:
            yield p,line

def two_singletons(p,w):
    """Return rejection step 1 or 2, or 0 if passed. Infinity precedes D1."""
    if not p.startswith('11000'):
        return 0
    s=[SPLITS[ord(c.upper())-65] for c in w]
    a,b=s.index('1'),s.index('2')
    def Bsign(t):
        # B(t) at a singleton, B'(t) at a simple pair root, B monic.
        return (-1)**sum(len(A)==2 for A in s[t+1:])
    def options(x,e):
        m=int(p[SPLITS.index(e)])
        if m==0:
            return {0}
        if s.count(e)==m:
            signs=set()
            for t,A in enumerate(s):
                if A==e:
                    dsign=-1 if a<t<b else 1
                    signs.add(Bsign(t)*dsign*(1 if t<x else -1))
            if len(signs)==1:
                return signs
        return {-1,0,1}
    if Bsign(b) not in options(a,'12') or Bsign(a) not in options(b,'12'):
        return 1
    common={-1,0,1}
    for x in (a,b):
        for j in '345':
            common.intersection_update(Bsign(x)*z for z in options(x,s[x]+j))
    return 0 if common else 2

def normalize(w):
    s=[SPLITS[ord(c.upper())-65] for c in w]
    if '35' in s:
        s=[''.join(sorted(t.translate(str.maketrans('23','32')))) for t in s]
    assert s.count('23')==1 and '35' not in s
    i=s.index('23')
    s=s[i+1:]+s[:i]
    if s.index('3')>s.index('2'):
        s.reverse()
    assert [x for x in s if x not in ('1','45')]=='14 25 3 34 4 24 2 34 15 24 25 14'.split()

def run(folder):
    rows={p:(q,int(n)) for p,q,n in map(str.split,(DATA/'input.txt').read_text().splitlines())}
    assert len(rows)==54 and list(rows)==sorted(rows)
    for p,(q,n) in rows.items():
        assert ''.join(str(9-sum(int(t) for S,t in zip(SPLITS,p) if len(set(S)&set(e))!=1))
                       for e in EDGES)==q
        rules(p,q)
    counts={}
    for p,t,u,v in map(str.split,(folder/'products.txt').read_text().splitlines()):
        assert int(t)==rows[p][1] and p not in counts
        counts[p]=[int(t),int(u),int(v)]+[0]*5
    assert list(rows)==list(counts)
    sample=[w for p,w in parse(folder/'words.txt') if p==SPECIAL]
    assert len(sample)==16
    for w in sample:
        normalize(w)
    (folder/'example.txt').write_text(''.join(w+'\n' for w in sample))
    linear=iter((DATA/'logs.txt').read_text().splitlines())
    higher=iter((DATA/'quadratic_logs.txt').read_text().splitlines())
    kinds=Counter()
    prior=[]
    final=[]
    after=[]
    for p,w in parse(folder/'retained.txt'):
        c=counts[p]
        if check(p,w,next(linear)):
            continue
        c[3]+=1
        step=two_singletons(p,w)
        if step==1:
            continue
        c[4]+=1
        if step==2:
            continue
        c[5]+=1
        after.append(p+' '+w+'\n')
        typ=check(p,w,next(higher),True)
        kinds[typ]+=1
        if typ:
            continue
        prior.append(p+" "+w+"\n")
        c[6]+=1
        if accepts(p,rows[p][0],w):
            c[7]+=1
            final.append((p,w))
    assert next(linear,None) is None and next(higher,None) is None
    (folder/'pre_wr.txt').write_text(''.join(prior))
    (folder/'post_residues.txt').write_text(''.join(after))
    (folder/'stages.txt').write_text(''.join(p+' '+' '.join(map(str,c))+'\n' for p,c in counts.items()))
    (folder/'candidates.txt').write_text(''.join(f'{p} {rows[p][0]} {c[-1]}\n' for p,c in counts.items() if c[-1]))
    (folder/'survivors.txt').write_text(''.join(f'{p} {w}\n' for p,w in final))
    assert len(final)==len(set(final))
    report=['profiles checked 54, quartet degree checks 270, example words 16',
            'quadratic stage: excess charges %d, combinations %d'%(kinds[2],kinds[1])]
    for d in [2,3,4,0]:
        block={p:c for p,c in counts.items() if not d or p[:5].count('1')==d}
        cols=list(zip(*block.values()))
        profiles=[p for p,c in block.items() if c[-1]]
        missing=Counter()
        for p in profiles:
            zeros=[e for e,t in zip(EDGES,p[5:]) if t=='0']
            assert len(zeros)<=1
            for i,j in zeros:
                assert p[int(i)-1]==p[int(j)-1]
            missing.update(zeros or ['none'])
        lengths=Counter(len(w) for p,w in final if p in block)
        report+=['d='+str(d or 'all'),
                 'words    '+' '.join(str(sum(col)) for col in cols),
                 'profiles '+' '.join(str(sum(t>0 for t in col)) for col in cols),
                 'missing  '+str(dict(sorted(missing.items()))),
                 'lengths  '+str(dict(sorted(lengths.items())))]
    (folder/'summary.txt').write_text('\n'.join(report)+'\n')
    print(*report,sep='\n')
