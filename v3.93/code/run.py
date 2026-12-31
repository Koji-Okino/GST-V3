"""Verify the four exclusions and regenerate the v3.93 tables. No optimization."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json, resource, sys
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(i for i in (soft,hard,27_500_000_000) if i>=0),hard))
if not __debug__:
    raise RuntimeError('Enable assertions')
import five, path, second, triangle16, vieta
ROOT=Path(__file__).resolve().parents[1]
def join(*a):
    return ' '.join(map(str,a))

def compute():
    def load(f,digest):
        raw=(ROOT/'data'/f).read_bytes()
        assert sha256(raw).hexdigest()==digest
        return [tuple(s.split()) for s in raw.decode('ascii').splitlines()]
    table=load('candidates.txt','81ebb23d3be72a9921ee0d42e67c4f8dd2470e1f83dbbdc6ee1b207e881f7b51')
    rows=load('survivors.txt','e54c001172e9fb2640cfef7c98837f24c11908e2279777fe54d485923781c0bc')
    assert len(rows)==len(set(rows))==1210
    assert len(table)==len(set(p for p,q,k in table))==10
    assert Counter(p for p,w in rows)=={p:int(k) for p,q,k in table}
    for p,q,k in table:
        assert len(p)==15 and sum(map(int,p))==19
        assert q==''.join(str(9-sum(int(d) for c,d in zip(five.LABELS,p)
                       if len(set(c)&set(e))!=1)) for e in five.LABELS[5:])
    for p,w in rows:
        assert w.startswith('A') and set(w.upper())<=set(vieta.LETTERS)
        assert all(int(d)-w.upper().count(c) in (0,2) for d,c in zip(p,vieta.LETTERS))
    print('Input digests, 10 profiles, residual degrees and all 1210 rows checked.')
    records=[json.loads(s) for s in (ROOT/'data/vieta.jsonl').read_text(encoding='ascii').splitlines()]
    V=vieta.verify_all(rows,records)
    assert V==second.all_sums(rows,records)
    assert len(records)==66 and len(V)==256
    proofs=[]
    for i,p,w,targets,r,terms in records:
        a=sum(type(t) is int for wt,t in terms)
        proofs.append(join(i,p,w,r,a,len(terms)-a,*targets))
    nt=sum(len(t[-1]) for t in records)
    ng=sum(type(s) is int for t in records for _,s in t[-1])
    assert (nt,ng)==(924,290)
    print('Both verifiers: 66/66 certificates, 290 gaps, 634 root sums, 256 rows.')
    assert rows[986]==('111001112212222','AbNhLcKgLNf') and V[987]==V[988]==987
    assert rows[987][1]=='AFnlGkClHnB'
    T={i for i,(p,w) in enumerate(rows,1) if p==triangle16.PROFILE}
    assert triangle16.check([rows[i-1][1] for i in sorted(T)])
    F=five.check(rows)
    assert len(F)==72 and sum(len(v[2]) for v in F.values())==690
    assert len({x for _,_,v in F.values() for x in v})==51
    assert Counter(v[0] for v in F.values())=={1:60,2:12}
    P0=path.check(w for p,w in rows if p==path.PROFILE)
    P={i:P0[w] for i,(p,w) in enumerate(rows,1) if p==path.PROFILE and w in P0}
    assert (len(T&V.keys()),len(F.keys()&V.keys()),len(P.keys()&V.keys()))==(4,58,16)
    assert not (T & F.keys() or T & P.keys() or F.keys() & P.keys())
    index=[];keep=[];excluded=[];fiveproof=[];pathproof=[]
    hits=Counter()
    for i,(p,w) in enumerate(rows,1):
        reasons=[]
        if i in V: reasons.append('V'+str(V[i]))
        if i in T: reasons.append('T')
        if i in F:
            k,r,z=F[i]
            reasons.append('F'+str(k))
            fiveproof.append(join(i,k,r,*z))
        if i in P:
            reasons.append('P'+str(P[i]))
            s=path.arc(w)
            pathproof.append(join(i,s,path.order(s),P[i],'direct' if path.obstruction(s) else 'exchange'))
        if reasons:
            hits[p,reasons[0][0]]+=1
            index.append(join(i,p,w,*reasons))
            excluded.append(join(p,w))
        else:
            keep.append(join(p,w))
    assert len(keep)==872 and len(excluded)==len(index)==338
    assert sorted(keep+excluded)==sorted(join(*r) for r in rows)
    assert not set(keep)&set(excluded)
    totals=Counter(s.split()[0] for s in keep)
    assert len(totals)==8
    assert {p:totals[p] for p in totals if p.startswith('111')}=={path.PROFILE:134}
    assert [e for e,d in zip(five.LABELS[5:],path.PROFILE[5:]) if d=='1']==['12','13','24','35']
    assert sorted(w for p,w in (s.split() for s in keep) if p=='110002112121223')==['AjOgBhL','AlHbGoJ']
    candidates=[]; flow=[]
    print('Profile residual input V T F P excluded left')
    for p,q,k in table:
        counts=[hits[p,t] for t in 'VTFP']
        assert sum(counts)+totals[p]==int(k)
        flow.append(join(p,q,k,*counts,sum(counts),totals[p]))
        print(flow[-1])
        if totals[p]:candidates.append(join(p,q,totals[p]))
    assert [sum(m for (p,t),m in hits.items() if t==tag) for tag in 'VTFP']==[256,12,14,56]
    print('Disjoint counts: 256 + 12 + 14 + 56 = 338.')
    print('Retained by singleton degree: 738 + 134 = 872. Profiles: 7 + 1 = 8.')
    return dict(candidates=candidates,survivors=keep,excluded=excluded,index=index,
                flow=flow,certificates=proofs,five=fiveproof,path=pathproof)

if __name__=='__main__':
    tables=compute()
    args=sys.argv[1:]
    if args:
        assert len(args)==2 and args[0]=='--export'
        dest=Path(args[1]);dest.mkdir()
    for name,values in tables.items():
        buf=('\n'.join(values)+'\n').encode('ascii')
        if args:(dest/(name+'.txt')).write_bytes(buf)
        else:assert (ROOT/'results'/(name+'.txt')).read_bytes()==buf,name
    print('Eight tables exported.' if args else 'All eight tables match byte for byte.')
