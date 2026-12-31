"""Coprime screen at h=11. See ELEVENTH.md. No ranks are assumed."""
from bisect import bisect_right
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import gcd,comb

if not __debug__:
    raise RuntimeError('Assertions required')
n = 10
D = (3*n*n+15*n+2)//2
L = n*(n+2)
assert (L,D) == (120,226)


@cache
def costs(j,c):
    """Minimum cost without the additive 2j, by removing the first block."""
    f = [0]
    for i in range(1,D):
        f.append(min(f[i-l]+(j+l)*(j+l+1) for l in range(1,min(i,c)+1)))
        if f[-1]+2*j >= D-n:
            break
    assert all(x < y for x,y in zip(f,f[1:]))
    return f


def intervals(e,m):
    """Each row j has three half-open intervals of i, one per stage."""
    a = min(n,max(2,e-n-1))
    bound = L+comb(n-a+1,2)
    for j in range(e-2):
        J = j+1
        lo = n//J
        hi = (m*(e-j-2)-1)//e
        if m >= bound:
            hi = min(hi,(bound-1)//J)
        if m-e >= n+2:
            hi = min(hi,lo+e-J)
        if hi <= lo:
            continue
        if j == 0:
            b = (e-n)//2
            lo = max(lo,b*(m-1)//(b+1)+1)
            if lo < hi:
                yield j,lo,lo,lo,hi
            continue
        if lo == 0 and (m-n)//2*(e-j-1) < j:
            yield j,0,0,0,1
        if e >= L or (j >= n and m >= L+comb(n-min(n,max(1,j-n))+1,2)):
            continue
        lo = max(1,lo)
        c0 = (e-max(n,j))//2
        c = max(c0,1+min((e-n-2+j)//2,(e-j-1)//4))
        while lo < hi and lo < c0 and (lo+j)*(lo+j+1)+2*lo <= m-n:
            lo += 1
        lo = max(lo,bisect_right(costs(j,c0),m-n-2*j))
        if hi <= lo:
            continue
        mid = max(lo,bisect_right(costs(j,c),m-n-2*j))
        # Invert 3i+2j ceil(i/c) <= m-n-2 by counting whole blocks first.
        g,b = divmod(m-n-2,3*c+2*j)
        end = max(mid,g*c+max(0,(b-2*j)//3)+1)
        yield j,lo,min(hi,mid),min(hi,end),hi


@cache
def balanced(i,j,c):
    """Independent bounded minimum by balancing all feasible block counts."""
    best = D
    for g in range((i-1)//c+1,i+1):
        z,b = divmod(i,g)
        best = min(best,2*j+(j+z+1)*(g*(j+z)+2*b))
    return best


def direct(e,m):
    """Enumerate A=i+1 and B=j+1 without inverting any block threshold."""
    z = max(0,min(n-2,2*n+1-e))
    bound = L+z*(z+1)//2
    for A in range(1,m):
        last = e-2-(A*e)//m
        if e >= L and A > 1:
            last = min(last,1)
        if m >= bound:
            last = min(last,(bound-1)//A)
        for B in range(n//A+1,last+1):
            if m >= e+12 and (A-e+B)*B > n:
                continue
            i,j = A-1,B-1
            stage = 3
            if not i*j:
                H,M = (e,m) if B == 1 else (m,e)
                p = A*B-1
                if H >= n+2*((p-1)//(M-p-1)+1):
                    continue
            else:
                z = max(0,min(n-1,2*n+1-B))
                if B > n and m >= L+z*(z+1)//2:
                    continue
                u = e-max(n,j)
                if u >= 2*A and (A+B-2)*(A+B-1)+2*i <= m-n:
                    continue
                c0 = u//2
                c = max(c0,min((e-n+j)//2,(e-j+3)//4))
                # Sum (j+l)(j+l+1) >= (2j+2)i + j(j+1) for nonempty blocks.
                if (2*j+2)*i+j*(j+3) <= m-n:
                    if balanced(i,j,c0) <= m-n:
                        continue
                    if balanced(i,j,c) <= m-n:
                        stage = 1
                if stage == 3 and m >= n+2+3*i+2*((i+c-1)//c)*j:
                    stage = 2
            yield i,j,stage


def gap_progressions(E,M):
    """Bit q marks q>M with q=EM-AE-BM and AB>n, using geometric sums."""
    bits = 0
    for B in range(1,E-1):
        last = ((E-B-1)*M-1)//E
        count = last-n//B
        if count > 0:
            bits |= (((1 << (E*count))-1)//((1 << E)-1)) << ((E-B)*M-E*last)
    return bits


def gap_complement(E,M):
    """Mark representable sums by doubling. Omit boundary gaps separately."""
    f = E*M-E-M
    present = 1
    for step in (E,M):
        while step <= f:
            present |= present << step
            step *= 2
    bits = (~present) & ((1 << (f+1))-(1 << (M+1)))
    for A in range(1,n+1):
        for B in range(1,n//A+1):
            q = E*M-A*E-B*M
            if q > M:
                bits &= ~(1 << q)
    return bits


def descents(origins):
    """Verify all smaller pairs and gap masks by two semigroup constructions."""
    limit = max(m for e,m in origins)
    low = max(e for e,m in origins)
    forward = {pair:set() for pair in origins}
    reverse = [set() for _ in range(limit+1)]
    masks = {}
    for E in range(12,low+1):
        for M in range(E+1,limit+1):
            if gcd(E,M) != 1:
                continue
            key = E,M
            masks[key] = gap_progressions(E,M)
            assert masks[key] == gap_complement(E,M)
            # Nonnegative linear combinations, then unordered pairs.
            gen = {a*E+b*M for a in range(limit//E+1)
                   for b in range(int(a==0),(limit-a*E)//M+1)}
            for pair in combinations(sorted(gen),2):
                if pair != key and pair in forward:
                    forward[pair].add(key)
            # Independently, forward reachability by either addition.
            reach = bytearray(limit+1)
            reach[0] = 1
            for v in range(E,limit+1):
                if reach[v-E] or (v >= M and reach[v-M]):
                    reach[v] = 1
                    reverse[v].add(key)
    result = {}
    count = 0
    for (e,m),keys in forward.items():
        assert keys == (reverse[e] & reverse[m])-{(e,m)}
        count += len(keys)
        bits = 0
        for E,M in keys:
            assert E <= e and M <= m and E+M < e+m
            bits |= masks[E,M]
        result[e,m] = bits
    print("Origins, target pairs tested, strict inclusions",len(origins),len(masks),count)
    assert (len(origins),len(masks),count) == (6555,8350,153613)
    return result


def screen():
    """Compare initial stages pointwise. A byte encodes each pair (i,j)."""
    pending = {}
    stages = Counter()
    for e in range(n+2,D):
        for m in range(e+1,D):
            if gcd(e,m) > 1:
                continue
            a = bytearray(e*m)
            b = bytearray(e*m)
            blocks = []
            for j,s,t,u,v in intervals(e,m):
                assert 0 <= s <= t <= u <= v < m and 0 <= j < e-2
                start = j*m
                a[start+s:start+v] = b'\1'*(t-s)+b'\2'*(u-t)+b'\3'*(v-u)
                if u < v:
                    blocks.append((j,u,v))
            for i,j,stage in direct(e,m):
                b[j*m+i] = stage
            assert a == b,(e,m)
            for stage in (1,2,3):
                stages[stage] += a.count(stage)
            if blocks:
                pending[e,m] = blocks
    print("Initial, enlarged cap, conductor, retained",sum(stages.values()),*stages.values())
    assert stages == {1:2029,2:2040385,3:3620173}
    return pending


def main():
    pending = screen()
    masks = descents(pending)
    count = Counter()
    boundary = Counter()
    lo = 10**9
    hi = emax = mmax = kmax = qmax = 0
    digest = sha256()
    for (e,m),blocks in pending.items():
        bits = masks[e,m]
        for j,u,v in blocks:
            for i in range(u,v):
                r = i*e+j*m
                q = e*m-e-m-r
                k = (i+1)*(j+1)
                assert q > m and k > n
                if (bits >> q) & 1:
                    count['descent'] += 1
                    continue
                if i*j and e >= 12+3*j+2*i:
                    count['reverse'] += 1
                    continue
                if not i*j:
                    H,M,p = (e,m,i) if j == 0 else (m,e,j)
                    if M > 2*p or p*H-n <= M:
                        count['pure test'] += 1
                        continue
                if k == 11:
                    boundary[i,j] += 1
                count['mixed' if i*j else 'pure'] += 1
                lo = min(lo,r)
                hi = max(hi,r)
                emax,mmax,kmax,qmax = max(emax,e),max(mmax,m),max(kmax,k),max(qmax,q)
                digest.update(f'{e}\t{m}\t{q}\t{i}\t{j}\t{r}\t{k}\n'.encode('ascii'))
    print("Full descent, reversed conductor, pure test",count['descent'],count['reverse'],count['pure test'])
    print("Retained, pure, mixed",count['pure']+count['mixed'],count['pure'],count['mixed'])
    print("k=11",sum(boundary.values()),sorted(boundary.items()))
    print("r range, maxima e,m,q,k",lo,hi,emax,mmax,qmax,kmax)
    print("SHA256 of e,m,q,i,j,r,k TSV (LF, no header, order e,m,j,i)",digest.hexdigest())
    assert count['descent']==1406536 and count['reverse']==38502 and count['mixed']==2174700
    assert sum(count.values()) == 3620173 and count['pure'] == 435 and not count['pure test']
    assert boundary == {(0,10):8,(10,0):10}
    assert (lo,hi,emax,mmax,qmax,kmax) == (62,12915,119,191,14975,3150)
    assert digest.hexdigest() == 'ac53cea0e6906ec42fe2f81c9cf33bfdb8b3f08bcbe5264764a36826c9ab8c28'


if __name__ == "__main__":
    main()
