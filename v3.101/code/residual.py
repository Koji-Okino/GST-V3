"""Exact logarithmic verification for the unmarked-quadratic certificates."""
import limit
from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LET = 'ABCDEFGHIJKLMNO'
SUB = [(i,) for i in range(5)] + list(combinations(range(5), 2))
SUBS = dict(zip(LET, SUB))
PROFILE = '110002122212122'


def orbit(p, w):
    out = set()
    for perm in permutations(range(5)):
        tab = ''.join(LET[SUB.index(tuple(sorted(perm[i] for i in s)))] for s in SUB)
        if ''.join(p[LET.index(c)] for c in tab) != p:
            continue
        for seq in (w, w[::-1]):
            s = seq.translate(str.maketrans(LET + LET.lower(), tab + tab.lower()))
            k = s.upper().index('A')
            x = s[k:] + s[:k].swapcase()
            out.add(x if x[0] == 'A' else x.swapcase())
    return out


def ints(row):
    return all(type(a) is int for a in row)


def coeff(row,c,count=1):
    # One formal variable per prime. The symbol 'one' is log2(2).
    # Requiring its coefficient and every other exponent to vanish is exact.
    c=abs(c)
    assert c
    row['one']+=0
    for p in range(2,c+1):
        while not c%p:
            row['one' if p==2 else ('prime',p)]+=count
            c//=p

def sub(a, b):
    v = a.copy()
    v.subtract(b)
    return v


def dist(i, j):
    assert i != j
    return ('d', min(i,j), max(i,j))


class Chart:
    def __init__(self, p, w, V):
        assert p == PROFILE
        n = len(w)
        self.n, self.w, self.V = n, w.upper(), V
        self.pairs = set()
        self.arcs = [(i,i) for i in range(n)]
        self.val, self.invis, self.roots = [], [], []
        deg = dict(zip(LET, map(int,p)))
        assert all(deg[c] - self.w.count(c) in (0,2) for c in LET)
        for v in V:
            assert len(v)==5 and ints(v) and any(v) and sum(v)==0 and max(map(abs,v))<=2
            b = {c:sum(v[i] for i in SUBS[c]) for c in LET}
            invisible = {c for c in LET if deg[c] and not b[c]}
            values = [b[c] if x.isupper() else -b[c] for c,x in zip(self.w,w)]
            assert all(abs(a)<=4 for a in values)
            visible = [i for i,a in enumerate(values) if a]
            assert len(visible)>=2
            idx = []
            for a,z in zip(visible[-1:]+visible[:-1],visible):
                # The closing visible sample has the opposite sign.
                gap = (z-a)%n-1
                if values[a]*values[z]*(-1)**(gap+(z<a)) < 0:
                    idx.append(len(self.arcs))
                    self.arcs.append((a,z))
            assert len(idx)+sum(deg[c] for c in invisible)==9
            self.val.append(values)
            self.invis.append(invisible)
            self.roots.append(idx)
        # Even slots are marks, odd slots are the intervening open gaps.
        self.slots = [{(2*a+d)%(2*n) for d in range(1,2*((z-a)%n))}
                      for a,z in self.arcs]

    def form(self, j, u, c, remove):
        assert 1<=abs(c)<=100
        active = self.invis[j] - remove
        row = Counter({('scalar',j):1}); coeff(row,c)
        row.update(dist(u,k) for k,x in enumerate(self.w) if x in active)
        row.update(dist(u,k) for k in self.roots[j])
        row.update(('hidden',x,u) for x in sorted(active) if x not in self.w)
        return row

    def dependence(self, J, c):
        assert len(J)==len(c)==len(set(J))==3 and ints(J+c)
        assert all(0<=j<len(self.V) for j in J) and all(1<=abs(a)<=100 for a in c)
        assert not any(sum(self.V[j][k]*a for j,a in zip(J,c)) for k in range(5))

    def equation(self, key):
        if key[0]=='h':
            _,j,S=key
            assert type(j)==int and 0<=j<len(self.V)
            assert len(S)==1 and S in 'FHIJLNO' and S not in self.w and S not in self.invis[j]
            # Evaluate at both roots of the hidden split S, with multiplicity.
            # Logarithms of the absolute resultants are indexed by unordered pairs.
            a=abs(sum(self.V[j][k] for k in SUBS[S]))
            row=Counter({('scalar',j):2,('b',S):-1})
            for k,x in enumerate(self.w):
                if x in self.invis[j]: row['hidden',S,k]+=1
            for k in self.roots[j]: row['hidden',S,k]+=1
            for x in sorted(self.invis[j]):
                if x not in self.w: row['res',*sorted([x,S])]+=1
            coeff(row,a,-2)
            return row
        if key[0]=='m':
            _,j,g = key
            assert ints([j,g]) and 0<=j<len(self.V) and 0<=g<self.n
            a = self.val[j][g]
            assert a
            row = self.form(j,g,1,set())
            row['mark',g] -= 1
            coeff(row,a,-1)
            return row
        _,J,c,s,u = key
        assert key[0]=='r' and ints([s,u]) and s in (0,1,2)
        self.dependence(J,c)
        assert u in self.roots[J[s]]
        i,j = [h for h in range(3) if h!=s]
        # After cancellation the only possible simultaneous zeros would
        # be residual roots of all three forms at the same point.
        for v,y in product(self.roots[J[i]], self.roots[J[j]]):
            assert not self.slots[u].intersection(self.slots[v],self.slots[y])
        shared = set.intersection(*(self.invis[h] for h in J))
        return sub(self.form(J[i],u,c[i],shared), self.form(J[j],u,c[j],shared))

    def compare(self,u,v,J,c):
        """Prove u<v in the common lift of the two open arcs."""
        self.dependence(J,c)
        n = self.n
        assert ints([u,v]) and n<=u<len(self.arcs) and n<=v<len(self.arcs)
        i, = [j for j in J if u in self.roots[j]]
        j, = [j for j in J if v in self.roots[j]]
        assert i!=j
        k, = [r for r in J if r!=i and r!=j]
        a,b = self.arcs[u]
        d,e = self.arcs[v]
        assert (d-a)%n < (b-a)%n <= (e-a)%n
        # Exclude a tie by the reduced residual equation argument.
        assert all(not self.slots[u].intersection(self.slots[v],self.slots[r])
                   for r in self.roots[k])
        for gap in range((d-a)%n,(b-a)%n):
            g = (a+gap)%n
            # In a putative reverse order v<t<u, take a generic test
            # point t in this gap. Of u and v only u is to its right.
            signs = []
            for idx,coef in zip(J,c):
                vals = self.val[idx]
                h = next(z for z in range(g+1,g+n+1) if vals[z%n])
                flips = h-g-1 + h//n
                for r in self.roots[idx]:
                    if 2*g+1 in self.slots[r]:
                        assert r in (u,v)
                        flips += int(r==u)
                signs.append(coef*vals[h%n]*(-1)**flips)
            assert min(signs)>0 or max(signs)<0
        self.pairs.add((u,v))

    def cyclic(self, points):
        def one_turn(L):
            ends = [z for ab in L for z in ab]
            return sum((b-a)%self.n for a,b in zip(ends,ends[1:]+ends[:1]))==self.n
        if one_turn([self.arcs[x] for x in points]):
            return True
        for j in range(4):
            u,v,r,s = points[j:] + points[:j]
            if (u,v) in self.pairs:
                hull = (self.arcs[u][0],self.arcs[v][1])
                if one_turn([hull,self.arcs[r],self.arcs[s]]):
                    return True
        return False

    def inequality(self, key):
        if key[0]=='der':
            _,g,J,c,q,h,l = key
            self.dependence(J,c)
            assert ints([g,q,h,l]) and 0<=g<self.n
            assert q in range(3) and h in range(3) and q!=h and l in (-1,3-q-h)
            signs, logs = [], []
            for j,a in zip(J,c):
                r = self.val[j]
                assert not r[g] and all(2*g not in self.slots[k] for k in self.roots[j])
                m = next(z for z in range(g+1,g+self.n) if r[z%self.n])
                signs.append(a*r[m%self.n]*(-1)**(m-g-1+m//self.n))
                logs.append(self.form(j,g,a,{self.w[g]}))
            assert all(x*signs[q]<0 for t,x in enumerate(signs) if t!=q)
            row = sub(logs[q],logs[h])
            if l!=-1:
                row.update(sub(logs[q],logs[l]))
                row['one'] -= 2
            return row, l==-1
        i,j,k,l,u,v = key
        assert ints(key) and (u,v) in ((1,0),(0,1),(1,1))
        points = [i,j,k,l]
        assert len(set(points))==4 and all(0<=x<len(self.arcs) for x in points)
        assert self.cyclic(points)
        row = Counter({dist(i,k):u+v, dist(j,l):u+v,
                       dist(i,j):-u, dist(k,l):-u, dist(i,l):-v, dist(j,k):-v,
                       'one':-2*u*v})
        return row, u+v==1


def challenge(s,t,j,k,b):
    # log2(2^b S(p_j) det(k,t)^2 / (S(p_t) det(j,k)^2)) >= 0.
    return Counter({'one':b,('hidden',s,j):1,('hidden',s,t):-1,
                    dist(k,t):2,dist(j,k):-2})


def verify(rows, records):
    assert records and len(records)%2==0
    covered, stats = set(), []
    for index,record in enumerate(records):
        i,p,w,members,V,E,T,C,cut = record
        assert ints([i]+members) and 1<=i<=len(rows) and list(rows[i-1])==[p,w]
        words = orbit(p,w)
        assert members==[j for j,(q,x) in enumerate(rows,1) if q==p and x in words]
        s,t,j,k,b,mult = cut
        assert len(s)==1 and s in 'FHIJLNO' and s not in w.upper()
        assert ints([t,j,k,b,mult]) and mult>0 and len({t,j,k})==3
        assert all(0<=x<len(w) for x in (t,j,k))
        if index%2==0:
            assert i in members and not covered.intersection(members)
            covered.update(members)
            first=(i,s,t,j,k,b)
        else:
            assert first[:5]==(i,s,t,k,j)
            # X/Y > sqrt(2), X/Z > 4 suffice, as do X/Y > 2, X/Z > 2.
            assert (first[5],b) in ((1,4),(2,2))
            if first[5]==1:
                assert 4**2 < 2*3**2
            else:
                assert 2**first[5]==2**b==4
        chart = Chart(p,w,V)
        for u,v,J,c in C:
            chart.compare(u,v,J,c)
        assert len(chart.pairs)==len(C)
        total = Counter()
        for symbol,x in challenge(s,t,j,k,b).items():
            total[symbol]+=mult*x
        strict = 0
        for terms,eq in ((E,True),(T,False)):
            for *key,a in terms:
                assert type(a) is int and a and (eq or a>0)
                if eq:
                    row = chart.equation(key)
                else:
                    row,is_strict = chart.inequality(key)
                    strict += int(is_strict)
                for symbol,x in row.items():
                    total[symbol] += a*x
        assert strict>0 and not any(total.values())
        stats.append((i,w,b,mult,len(V),len(chart.arcs)-len(w),
                      sum(e[0]=='m' for e in E),sum(e[0]=='r' for e in E),
                      sum(e[0]=='h' for e in E),sum(t[0]!='der' for t in T),sum(t[0]=='der' for t in T),
                      strict,len(T)-strict,len(C)))
    return sorted(covered),stats


if __name__=='__main__':
    rows = [s.split() for s in (ROOT/'data/survivors.txt').read_text().splitlines()]
    records = list(map(json.loads,(ROOT/'data/residual.jsonl').read_text().splitlines()))
    covered,stats = verify(rows,records)
    print('row word bound multiplier contrasts roots marks residuals unmarked quadruples derivatives strict weak comparisons')
    for s in stats:
        print(*s)
    print('Covered:',covered)
