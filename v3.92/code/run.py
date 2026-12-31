"""Reconstruct the entire reduction from the v3.91 catalogue and integer certificates."""
import hashlib, json, sys
from pathlib import Path
from itertools import permutations, combinations
from collections import Counter
from functools import lru_cache
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (soft,hard,27_500_000_000) if x>=0),hard))
import certificate as cert, second, hand, arcs, bridge
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
HASH={'candidates.txt':'8fd6571e79f9e73172dd03f405b78859546bcc2a7c07c396b639175c1d1f20dd',
      'survivors.txt':'184b5a1029fcfcf9e6fec644bedb1f92da6d0318b68677f5907c10dbfe37a12e'}
def load(name):
    b=(DATA/name).read_bytes()
    assert hashlib.sha256(b).hexdigest()==HASH[name]
    return [tuple(l.split()) for l in b.decode('ascii').splitlines()]

@lru_cache(None)
def automorphisms(p):
    ans=[]
    for pi in permutations(range(5)):
        perm=[cert.SETS.index(tuple(sorted(pi[i] for i in s))) for s in cert.SETS]
        if ''.join(p[i] for i in perm)==p:
            t=''.join(cert.LETTERS[i] for i in perm)
            ans.append(str.maketrans(cert.LETTERS+cert.LETTERS.lower(),t+t.lower()))
    return ans

def orbit(p,w):
    ans=set()
    for perm in automorphisms(p):
        f=w.translate(perm)
        for s in (f,f[::-1]):
            cut=s.upper().index('A')
            z=s[cut:]+s[:cut].swapcase()
            ans.add(z if z.startswith('A') else z.swapcase())
    return ans

def join(*a):
    return ' '.join(map(str,a))

def run():
    table=load('candidates.txt')
    words=load('survivors.txt')
    assert len(set(words))==len(words)==1366
    assert len(table)==len(set(p for p,q,n in table))==11
    assert Counter(p for p,w in words)=={p:int(n) for p,q,n in table}
    for p,q,n in table:
        assert len(p)==15 and sum(map(int,p))==19
        assert q==''.join(str(9-sum(int(v) for v,u in zip(p,cert.SETS)
                               if len(set(e)&set(u))!=1)) for e in cert.SETS[5:])
    for p,w in words:
        assert w.startswith('A') and set(w.upper())<=set(cert.LETTERS)
        for c,m in zip(cert.LETTERS,p):
            delta=int(m)-w.upper().count(c)
            assert delta>=0 and delta%2==0
    print('v3.91 input hashes, 11 profiles, 1366 signed words and all residual degrees verified.')
    assigned={}
    def remove(i,why):
        assert type(i) is int and 1<=i<=len(words) and i not in assigned
        assigned[i]=why

    four={w for p,w in words if p==hand.p}
    hand.check(four)
    pairs={bridge.WORD,bridge.REVERSE}
    bridge.check(pairs)
    arcs.identities()
    positive, reflected=Counter(),Counter()
    for i,(p,w) in enumerate(words,1):
        if p==hand.p:remove(i,'quartet')
        if p==bridge.PROFILE and w in pairs:remove(i,'common')
        if p==arcs.PROFILE:
            s,_=arcs.arcs(w)
            assert set('BCFG')<=set(s) and s.count('H')%2==s.count('I')%2==0
            other=s[::-1].translate(str.maketrans('BCFGHIKNLM','CBGFIHNKML'))
            if arcs.blocked(s):positive[s]+=1
            if arcs.blocked(other):reflected[other]+=1
            if arcs.eliminate(w):remove(i,'arc')
    assert positive==reflected=={'AFBGOMMOC':4,'AFBGOMLLMOC':2}
    print('Positive arcs, before and after relabelling:', sorted(positive.items()))
    records=[json.loads(s) for s in (DATA/'certificates.jsonl').read_text().splitlines()]
    log=[]
    tally=Counter()
    for i,p,w,d,targets,terms in records:
        assert words[i-1]==(p,w) and i in targets
        group=orbit(p,w)
        assert targets==[j for j,(pp,ww) in enumerate(words,1) if pp==p and ww in group]
        neg=cert.check(p,w,d,terms)
        assert second.verify(p,w,d,terms)
        for j in targets:remove(j,('sum' if d==1 else 'product')+'-'+str(i))
        n=Counter(t[0] for t in terms)
        tally.update(n)
        log.append(join(i,p,w,d,n['Q'],n['D'],n['C'],neg,*targets))
    assert len(log)==36 and Counter(r[3] for r in records)=={1:21,2:15}
    assert tally=={'Q':504,'D':96,'C':66}
    print('Two integer checks on',len(log),'certificates. Terms:',sorted(tally.items()))
    counts=Counter(why.split('-')[0] for why in assigned.values())
    assert counts=={'quartet':4,'sum':84,'product':54,'arc':12,'common':2}
    split=Counter((sum(map(int,words[i-1][0][:5])),tag.split('-')[0]) for i,tag in assigned.items())
    assert split=={(2,'common'):2,(2,'product'):50,(3,'product'):4,(3,'quartet'):4,(3,'sum'):84,(3,'arc'):12}
    print('Disjoint exclusions:',sorted(counts.items()))
    keep=[(p,w) for i,(p,w) in enumerate(words,1) if i not in assigned]
    exc=[(p,w) for i,(p,w) in enumerate(words,1) if i in assigned]
    assert set(keep)|set(exc)==set(words) and not set(keep)&set(exc)
    freq=Counter(p for p,w in keep)
    flow=[join(p,q,n,int(n)-freq[p],freq[p]) for p,q,n in table]
    cand=[join(p,q,freq[p]) for p,q,_ in table if freq[p]]
    print(*flow,sep='\n')
    graphs=set()
    for p in freq:
        if p.startswith('111'):
            edges=[e for e,k in zip(cert.SETS[5:],p[5:]) if k=='1']
            assert len(edges)==4
            graphs.add(tuple(str(a+1)+str(b+1) for a,b in edges))
            deg=sorted(Counter(i for e in edges for i in e)[i] for i in range(5))
            triangle=any(all(e in edges for e in combinations(s,2)) for s in combinations(range(5),3))
            assert (deg,triangle) in [([0,1,2,2,3],True),([1,1,2,2,2],False)]
            if not triangle:assert p==arcs.PROFILE
    assert graphs=={('12','13','14','23'),('12','13','14','24'),('12','13','24','35')}
    print('Verified all three edge sets of Theorem 1.')
    assert len(cand)==10 and len(keep)==1210 and len(exc)==156
    assert {p:n for p,n in freq.items() if p.startswith('111')}=={
        '111001112122222':16,'111001112212222':2,'111001122212212':222}
    print('Remaining by singleton degree:',sorted(Counter(sum(map(int,p[:5])) for p,w in keep).items()))
    print('Retained:',len(cand),'profiles and',len(keep),'words.')
    return {'survivors':[join(*z) for z in keep], 'candidates':cand,
            'excluded':[join(*z) for z in exc],'flow':flow,'proofs':log,
            'index':[join(i,*words[i-1],assigned[i]) for i in sorted(assigned)]}

if __name__=='__main__':
    tables=run()
    assert sys.argv[1:]==[] or (len(sys.argv)==3 and sys.argv[1]=='--export')
    if len(sys.argv)==3:
        dest=Path(sys.argv[2]);dest.mkdir()
    for name,rows in tables.items():
        b=('\n'.join(rows)+'\n').encode('ascii')
        if len(sys.argv)==3:(dest/(name+'.txt')).write_bytes(b)
        else:assert (ROOT/'results'/(name+'.txt')).read_bytes()==b,name
    print('All six output tables', 'recreated.' if len(sys.argv)==3 else 'match byte for byte.')
