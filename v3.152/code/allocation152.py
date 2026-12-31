"""Enumerate fixed conjugate-pair allocations and search signed words."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
from math import gcd, prod
from pathlib import Path
from flint import fmpz_mat

path = Path(__file__).resolve().parents[1]/"data"/"profiles143.txt"
assert sha256(path.read_bytes()).hexdigest() == 'a45245ac774eba243d424b990b6ce3081685ce012f90563924be989529d6a2ed'
words = path.read_text("ascii").splitlines()
blocks = [(i,) for i in range(5)] + list(combinations(range(5),2))
points = [tuple(int(i in B)-int(4 in B) for i in range(4)) for B in blocks]


def planes():
    out=set()
    for base in ((1,-1,0,0,0),(1,1,-1,-1,0),(2,1,-1,-1,-1)):
        for v in set(permutations(base)):
            f = tuple(sum(v[i] for i in B) for B in blocks)
            f = max(f,tuple(-a for a in f))
            out.add((1, f, tuple(int(not x) for x in f)))
    assert len(out)==45
    return sorted(out)


def quadrics():
    out=set()
    for i,j,a,b,c in permutations(range(5)):
        for case in (0,1):
            vals=[]
            orders=[]
            for block in blocks:
                x=(i in block)-(j in block)
                y=(a in block)-(c in block)
                z=(b in block)-(c in block)
                f=x*x-y*y+y*z-z*z if not case else x*x-x*(y+z)-3*y*z
                vals.append((f>0)-(f<0))
                orders.append(0 if f else 1 if x or y or z else 2)
            out.add((2,tuple(vals),tuple(orders)))
    assert len(out)==70
    return sorted(out)


def cubics(ids):
    M = fmpz_mat([points[j] for j in ids])
    d = M.det()
    if not d:
        return ()
    adj = fmpz_mat([[int(x*d) for x in row] for row in M.inv().tolist()])
    rows = [[prod(int(v) for i,v in enumerate(q) if i!=j) for j in range(4)]
            for q in (fmpz_mat(points)*adj).tolist()]
    out=set()
    for sel in combinations([i for i,r in enumerate(rows) if any(r)],3):
        mat = fmpz_mat([rows[i] for i in sel])
        ker,n = mat.nullspace()
        if n!=1:
            continue
        y = [int(ker[i,0]) for i in range(4)]
        val = tuple(sum(a*b for a,b in zip(y,r)) for r in rows)
        z = gcd(*val)
        if not z:
            continue
        val = max(tuple(t//z for t in val),tuple(-t//z for t in val))
        orders = tuple(2 if i in ids else int(not t) for i,t in enumerate(val))
        out.add((3,val,orders))
    return out


BASE = planes()+quadrics()
CACHE = {}


def tests(w, extra):
    ts=BASE.copy()
    if extra and w.count(3)>=3:
        for ids in combinations([i for i,v in enumerate(w) if v>=2],4):
            if sum(w[i] for i in ids)<11:
                continue
            if ids not in CACHE:
                CACHE[ids] = cubics(ids)
            ts.extend(CACHE[ids])
    for k,values,orders in ts:
        count=sum(a for a,b in zip(w,values) if b)
        if not count:
            continue
        r=9*k-sum(a*b for a,b in zip(w,orders))
        assert r>=0
        if count>r+1:
            yield r,values,orders,k


def packed(w,extra):
    # One five-bit lane per test. The high bit detects underflow.
    t=list(tests(w,extra))
    guard=sum(16<<(5*j) for j in range(len(t)))
    assert all(0<=r<16 for r,_,_,_ in t)
    start=guard+sum(r<<(5*j) for j,(r,v,o,k) in enumerate(t))
    data=[]
    for i in range(15):
        pos=sum(1<<(5*j) for j,(r,v,o,k) in enumerate(t) if v[i]>0)
        neg=sum(1<<(5*j) for j,(r,v,o,k) in enumerate(t) if v[i]<0)
        flip=sum(1<<(5*j) for j,(r,v,o,k) in enumerate(t) if o[i]%2)
        change=sum(1<<(5*j) for j,(r,v,o,k) in enumerate(t) if k%2 and v[i])
        data.append((pos,change,pos|neg,flip))
    return guard,start,data


def passes(freq,pack):
    """Last positive bits are stored after intervening invisible flips."""
    n=sum(freq)
    if not n:
        return True
    guard,start,data=pack
    first=freq.index(1) if 1 in freq else next(i for i,f in enumerate(freq) if f)
    freq[first]-=1
    indices=tuple((i,*data[i]) for i,f in enumerate(freq) if f)
    def step(left,seen,last,budget):
        if not left:
            return True
        for i,pos,change,hit,flip in indices:
            if not freq[i]:
                continue
            old=last^flip
            match=seen&hit
            debit=(old^pos)&match
            b=budget-debit
            if b&guard==guard:
                freq[i]-=1
                if step(left-1,seen|hit,(old&~hit)|pos,b):
                    return True
                freq[i]+=1
            b=budget-(debit^(match&change))
            if b&guard==guard:
                freq[i]-=1
                if step(left-1,seen|hit,(old&~hit)|(pos^change),b):
                    return True
                freq[i]+=1
        return False
    pos,change,hit,flip=data[first]
    return step(n-1,hit,pos,start)


def run():
    totals=Counter()
    fails=Counter()
    new=Counter()
    names=set()
    allreal=[]
    buf=[]
    minlens=Counter()
    advanced=[]
    forced=Counter()
    force_types=Counter()
    cubic_rows=cubic_profiles=0
    for word in words:
        w=tuple(map(int,word))
        a=packed(w,False)
        b=packed(w,True) if w.count(3)>=3 else a
        # Count distinct signed tests per fixed profile, up to a common sign.
        if b is not a:
            distinct=set()
            for r,v,o,k in tests(w,True):
                if k!=3:
                    continue
                y=sum(x for x,t in zip(w,o) if t==2)
                z=sum(x for x,t in zip(w,v) if t)
                assert y==11 and r==9+z-y
                signs=tuple((t>0)-(t<0) for t in v)
                distinct.add((o,max(signs,tuple(-s for s in signs))))
            cubic_rows+=len(distinct)
            cubic_profiles+=bool(distinct)
        maskable=[i for i,x in enumerate(w) if x>=2]
        base=improved=-1
        good=[]
        for mask in range(1<<len(maskable)):
            freq=list(w)
            for j,i in enumerate(maskable):
                if mask>>j&1:
                    freq[i]-=2
            k=mask.bit_count()
            totals[k]+=1
            ok=passes(freq.copy(),a)
            yes=ok and (b is a or passes(freq,b))
            if ok:
                base=max(k,base)
            if yes:
                improved=max(k,improved)
                good.append(mask)
            else:
                fails[k]+=1
                new[k]+=ok
                names.add(word)
                if not mask:
                    allreal.append(word)
            buf.append(f"{word} {mask} {int(ok)} {int(yes)}\n")
        if improved<base:
            advanced.append((word,18-2*base,18-2*improved))
        if word=='000002222222220':
            assert good==list(range(512))
        never=[i for j,i in enumerate(maskable) if all(not (m>>j&1) for m in good)]
        forced[len(never)]+=1
        force_types.update((len(blocks[i]),w[i]) for i in never)
        if word in allreal:
            pair_counts=[m.bit_count() for m in good]
            labels=[''.join(str(n+1) for n in blocks[i]) for i in maskable]
            required=[('34','45'),('15',),('13',),('35','45'),('15','25','35')]
            hits=required[len(allreal)-1]
            assert tuple(h for j,h in enumerate(labels) if (1<<j) in good)==hits
            assert all(any(m>>labels.index(h)&1 for h in hits) for m in good)
            print(word,'passing',len(good),'pair range',min(pair_counts),max(pair_counts),
                  'at least one of',','.join(hits))
        assert improved>=0,word
        minlens[18-2*improved]+=1
    raw = ''.join(buf).encode('ascii')
    assert (path.parent/'allocations152.txt').read_bytes().replace(b'\r\n',b'\n') == raw
    digest=sha256(''.join(buf).encode('ascii')).hexdigest()
    assert digest=='7e8b1a3e25d50be17c08e79bd913d04e298fca09031f3f1efe3e030de1e33867'
    assert (len(words),sum(totals.values()),sum(fails.values()),sum(new.values()),len(names))==(964,62232,7683,22,496)
    assert len(allreal)==5 and len(advanced)==3
    assert sum(force_types.values())==74 and forced[0]==920
    assert minlens[0]==1
    assert (cubic_rows,cubic_profiles)==(2590,44)
    print('Table (30): each list is exact at k=1 and meets every passing allocation.')
    print('Distinct cubic tests counted per profile:',cubic_rows,'in',cubic_profiles,'profiles.')
    print('Allocations by number of nonreal pairs:',[totals[i] for i in range(10)])
    print('Exclusions including cubics:',[fails[i] for i in range(10)])
    print('Additional cubic exclusions:',[new[i] for i in range(10)])
    print('Improvements to minimum real multiplicity:',advanced)
    print('Profiles with a rejection:',len(names))
    print('Forced real factors by (block size, weight):',sorted(force_types.items()))
    print('Profiles by forced real factor count:',sorted(forced.items()))
    print('Sign tests alone, minimum real multiplicity:',sorted(minlens.items()))
    print('All-even sign tests: 512 of 512 pass.')
    print('Sign survivors:',len(buf)-sum(fails.values()),
          'after excluding zero real roots:',len(buf)-sum(fails.values())-1)
    print('Classification SHA-256:',digest)


if __name__=="__main__":
    run()
