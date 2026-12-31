"""Exact degree-18 profile sieve. Only the Python standard library is used."""
import limit
from collections import Counter
from hashlib import sha256
from pathlib import Path
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

# The five singletons, then the ten pairs in lexicographic order.
VERT = tuple(range(5))
PAIRS = tuple(combinations(VERT, 2))
BLOCK = tuple((i,) for i in VERT) + PAIRS
POINT = tuple(tuple(int(i in B) for i in VERT) for B in BLOCK)
PERM = tuple(permutations(VERT))
EDGES = tuple(tuple(PAIRS.index(tuple(sorted((p[i],p[j])))) for i,j in PAIRS)
              for p in PERM)


def linear_tests():
    # In each orbit take one of a vector and its negative.
    for base in ((1,-1,0,0,0), (1,1,-1,-1,0), (2,1,-1,-1,-1)):
        orbit = sorted({max(v,tuple(-a for a in v)) for v in permutations(base)})
        for v in orbit:
            assert sum(v)==0
            yield tuple(sum(v[i] for i in B) for B in BLOCK)


def cone_tests():
    # (order used in the sieve, sign or zero) at each binary point.
    def row(p,kind):
        i,j,k,l,m = p
        col = []
        for x in POINT:
            a,b,c = x[i]-x[j], x[k]-x[m], x[l]-x[m]
            q = a*a-b*b+b*c-c*c if kind==1 else a*a-a*(b+c)-3*b*c
            order = 0 if q else 2 if a==b==c==0 else 1
            col.append((order,(q>0)-(q<0)))
        return tuple(col)
    for kind in (1,2):
        orbit = sorted({row(p,kind) for p in PERM})
        assert len(orbit)==(10 if kind==1 else 60)
        yield from orbit


LINEAR = tuple(linear_tests())
assert Counter(v.count(0) for v in LINEAR)=={7:10, 5:15, 3:20}
CONES = tuple(cone_tests())
assert all(sum(o>0 for o,t in row)<=8 for row in CONES)
LINE_TESTS = tuple(tuple((int(x==0),(x>0)-(x<0)) for x in v) for v in LINEAR)


def partitions(n,k,cap):
    if not k:
        if not n:
            yield ()
        return
    for i in range(min(n,cap),-1,-1):
        if n-i <= (k-1)*i:
            for tail in partitions(n-i,k-1,i):
                yield (i,)+tail


def compositions(n,k):
    if k==1:
        yield (n,)
        return
    for i in range(n+1):
        for tail in compositions(n-i,k-1):
            yield (i,)+tail


def profiles():
    # s, rho are decreasing, with rho sorted only within equal s cells.
    for S in range(8):
        for s in partitions(S,5,S):
            for rho in product((0,1),repeat=5):
                if sum(rho)%2 or any(s[i]==s[j] and rho[i]<rho[j] for i,j in PAIRS):
                    continue
                b=tuple(int(rho[i]==rho[j]) for i,j in PAIRS)
                K=(18-2*S-sum(b))//2
                if K<0:
                    continue
                stabilizer=[e for p,e in zip(PERM,EDGES,strict=True)
                            if all((s[i],rho[i])==(s[p[i]],rho[p[i]]) for i in VERT)]
                for a in compositions(K,10):
                    if any(tuple(a[i] for i in e)>a for e in stabilizer):
                        continue
                    r=tuple(x+2*y for x,y in zip(b,a,strict=True))
                    t=tuple(sum(v for ij,v in zip(PAIRS,r,strict=True) if i in ij) for i in VERT)
                    assert tuple(x%2 for x in t)==rho
                    D=tuple(S+t[i]-2*s[i] for i in VERT)
                    z=tuple(D[i]+D[j]-9-v for (i,j),v in zip(PAIRS,r,strict=True))
                    assert not any(x%2 for x in z)
                    if min(z)<0:
                        continue
                    w=s+tuple(x//2 for x in z)
                    assert sum(w)==18
                    assert all(D[i]==sum(m for m,B in zip(w,BLOCK,strict=True) if i in B)
                               for i in VERT)
                    if all(sum(w[i] for i,x in enumerate(v) if not x)<=9 for v in LINEAR):
                        yield w


def order_test(w,tests):
    # Sort by budget to fail quickly. If a cone exceeds its budget,
    # support >=9 guarantees a visible label with positive weight.
    rows=[]
    for j,row in enumerate(tests):
        degree=9 if j<len(LINEAR) else 18
        n=degree-sum(w[i]*o for i,(o,t) in enumerate(row))
        if n<0:
            assert any(w[i] and t for i,(o,t) in enumerate(row))
            return None
        rows.append((n,j,row))
    rows.sort()
    odd=sum(t%2 for t in w)
    if not odd:
        return ()
    labels=[i for i,m in enumerate(w) if m]
    labels.sort(key=lambda i:(-sum(20*(n==0)+int(n==1) for n,j,row in rows if row[i][1]),
                              -w[i]))
    first=next(i for i in labels if w[i]%2)

    # A nonzero state records the last visible sign, reversed by every
    # intervening odd-order invisible occurrence. Budget counts down.
    def action(i,eps):
        return tuple((o,t*eps if j<len(LINEAR) else t) for n,j,row in rows
                     for o,t in (row[i],))
    moves={(i,eps):action(i,eps) for i in labels for eps in (1,-1)}

    def search(word,state,count,left,missing):
        if not missing:
            return word
        for i in labels:
            if i==word[-1][0] or not count[i]:
                continue
            need=missing+1-2*(count[i]%2)
            if need>left-1:
                continue
            for eps in (1,-1):
                nxt=[]
                for (budget,last),(o,t) in zip(state,moves[i,eps],strict=True):
                    if not t:
                        nxt.append((budget,-last if o%2 else last))
                    elif last==-t:
                        if not budget:
                            break
                        nxt.append((budget-1,t))
                    else:
                        nxt.append((budget,t))
                else:
                    count[i]-=1
                    answer=search(word+((i,eps),),nxt,count,left-1,need)
                    count[i]+=1
                    if answer is not None:
                        return answer
        return None

    count=list(w)
    count[first]-=1
    initial=[(n,row[first][1]) for n,j,row in rows]
    for length in range(odd,19,2):
        found=search(((first,1),),initial,count,length-1,odd-1)
        if found is not None:
            assert len(found)==length
            return found
    return False


def check_word(w,word):
    # Independent recount, including the closing interval of a half-turn.
    count=Counter(i for i,e in word)
    assert all(count[i]<=m and (m-count[i])%2==0 for i,m in enumerate(w))
    for j,row in enumerate(LINE_TESTS+CONES):
        d=9 if j<len(LINEAR) else 18
        n=d-sum(w[i]*o for i,(o,t) in enumerate(row))
        sign=1
        visible=[]
        for i,eps in word:
            order,value=row[i]
            if value:
                visible.append(sign*value*(eps if d==9 else 1))
            if order%2:
                sign=-sign
        if visible:
            visible.append(visible[0]*(-1 if n%2 else 1))
            assert sum(a!=b for a,b in zip(visible,visible[1:]))<=n


def histogram(ws):
    return tuple(sum(w.count(0)==15-k for w in ws) for k in range(9,16))


def main():
    ws=list(profiles())
    assert min(15-w.count(0) for w in ws)==9
    assert len(set(ws))==len(ws)==1054
    print('Linear rows:',len(LINEAR),'quadratic rows:',len(CONES))
    print('After linear tests:',len(ws),histogram(ws))
    cone=[]
    kept=[]
    words=[]
    for w in ws:
        word=order_test(w,LINE_TESTS+CONES)
        if word is None:
            continue
        cone.append(w)
        if word is False:
            continue
        check_word(w,word)
        kept.append(w)
        words.append(word)
    assert (len(cone),len(kept))==(1002,978)
    print('After quadratic tests:',len(cone),histogram(cone))
    print('After signs:',len(kept),histogram(kept))
    for name,stat in [('maximum',max),('singletons',lambda w:sum(w[:5])),
                      ('odd entries',lambda w:sum(m%2 for m in w))]:
        print(name,sorted(Counter(stat(w) for w in kept).items()))
    print('Minimum word lengths:',sorted(Counter(map(len,words)).items()))
    print('Extra real pairs required:',sorted(Counter((len(v)-sum(m%2 for m in w))//2
                                  for w,v in zip(kept,words,strict=True)).items()))
    text=''.join(''.join(map(str,w))+'\n' for w in sorted(kept))
    print('SHA-256 of lexicographically sorted profile rows (15 digits plus LF):',
          sha256(text.encode('ascii')).hexdigest())
    assert sha256(text.encode('ascii')).hexdigest()==(
        'ddd21cd557fc1a17ca68112d910513f235fdd49b96a0515d029d34f2f5180d4b')
    path=Path(__file__).resolve().parents[1]/'data'/'profiles141.txt'
    assert path.read_bytes()==text.encode('ascii')
    print('Profile table verified byte for byte.')


if __name__=='__main__':
    main()
