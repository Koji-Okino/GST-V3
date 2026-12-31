"""Second exact verifier for the extended determinant certificates.

Cut just before mark zero. Reconstruct the roots of each quotient from its
affine signs. Test the possible orders using four slots in each open gap.
Balance the integer exponents of the positive factors without taking logs.
"""
import limit
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys
from typing import NamedTuple

ALPHABET = "ABCDEFGHIJKLMNO"
LABELS = tuple("12345") + tuple(map("".join, combinations("12345", 2)))


def need(test, reason):
    if not test:
        raise ValueError(reason)


def integers(items):
    return all(type(i) is int for i in items)


def images(p, w):
    """Read both directions in the doubled word with its second half negated."""
    result = set()
    for perm in permutations("12345"):
        label = dict(zip("12345", perm))
        index = [LABELS.index("".join(sorted(label[c] for c in a))) for a in LABELS]
        if any(p[k] != p[i] for i,k in enumerate(index)):
            continue
        trans = dict(zip(ALPHABET, (ALPHABET[i] for i in index)))
        word = "".join(trans[c] if c.isupper() else trans[c.upper()].lower() for c in w)
        period = word + word.swapcase()
        for k, c in enumerate(period):
            if c == "A":
                for step in (-1,1):
                    result.add("".join(period[(k+step*i) % len(period)] for i in range(len(w))))
    return result


class Contrast(NamedTuple):
    value: list      # signed coefficient at each mark
    split: set       # split indices giving forced factors
    extra: list      # numerical indices of the residual roots


def positions(p, w, V):
    """Create the rank sets for the recorded points and all appended roots."""
    need(p == "110002122212122", "profile")
    n = len(w)
    letters = [ALPHABET.index(c.upper()) for c in w]
    missing = [int(d)-letters.count(k) for k,d in enumerate(p)]
    need(set(missing) <= {0,2}, "number of unrecorded roots")
    ranks = [{5*k} for k in range(n)]
    data = []
    for b in V:
        need(len(b)==5 and integers(b) and any(b) and sum(b)==0 and max(map(abs,b))<=2, "contrast")
        coeff = list(b) + [x+y for x,y in combinations(b,2)]
        split = {k for k,x in enumerate(coeff) if not x and int(p[k])}
        value = [coeff[k] if c.isupper() else -coeff[k] for k,c in zip(letters,w)]
        need(all(abs(x)<=4 for x in value), "visible coefficient")
        poles = [i for i,x in enumerate(value) if not x]
        degree = 9 - len(poles) - sum(missing[k] for k in split)
        # Monic unrecorded quadratics contribute no sign changes. Each
        # recorded linear factor changes sign at its own mark.
        signs = [(i,x*(-1)**sum(k>i for k in poles)) for i,x in enumerate(value) if x]
        need(degree>=0 and len(signs)>=2, "visible samples")
        prev, old = signs[-1]
        old *= (-1)**degree
        extra = []
        for i, x in signs:
            if old*x < 0:
                extra.append(len(ranks))
                gap = (i-prev) % n
                ranks.append({(5*prev+j) % (5*n) for j in range(1,5*gap)})
            prev, old = i,x
        need(len(extra)==degree, "not saturated")
        data.append(Contrast(value, split, extra))
    return letters, ranks, data


def restriction(u,v,J,c,data,ranks,n):
    """Derive a strict order, with a cut before the first arc."""
    owner = {k:j for j in J for k in data[j].extra}
    need(integers([u,v]) and u in owner and v in owner and owner[u]!=owner[v],
         "indices for strict comparison")
    last, = set(J).difference((owner[u],owner[v]))
    both = ranks[u] & ranks[v]
    need(both and all(both.isdisjoint(ranks[t]) for t in data[last].extra),
         "possible triple zero")
    # Unwrap both domains starting at the opening mark of u. A cut
    # strictly between v and u in reverse order lies in their overlap.
    size = 5*n
    start, = (x for x in range(0,size,5) if x not in ranks[u] and x+1 in ranks[u])
    need(start not in ranks[v], "second arc wraps")
    tx,ty = [{(x-start)%size for x in ranks[r]} for r in (u,v)]
    need(min(tx)==1 and max(tx)<=max(ty)<size-1, "arc ends")
    for x in both:
        if x%5!=1:
            continue
        gap = x//5
        terms = []
        for j,a in zip(J,c):
            vals = data[j].value
            left = max(i if i<=gap else i-n for i,b in enumerate(vals) if b)
            # Propagate from the preceding visible sample, changing sign
            # at each removed mark and at v, the only crossed residual.
            flips = gap-left+int(left<0)+int(j==owner[v])
            terms.append(a*vals[left%n]*(-1)**flips)
        need(min(terms)>0 or max(terms)<0, "possible reverse order")
    return u,v,start


def orders(ids, ranks, n, constraints):
    need(len(set(ids))==4 and all(0<=k<len(ranks) for k in ids), "four indices")
    count = 0
    filters = [(ids.index(u),ids.index(v),cut) for u,v,cut in constraints
               if u in ids and v in ids]
    for values in product(*(ranks[k] for k in ids)):
        if any((values[i]-cut)%(5*n)>=(values[j]-cut)%(5*n) for i,j,cut in filters):
            continue
        a,b,c,d = values
        # Strict inequalities also detect ties, including ties at a mark.
        need(0 < (b-a) % (5*n) < (c-a) % (5*n) < (d-a) % (5*n), "cyclic order")
        count += 1
    need(count, "empty domain")
    return count


def check(p, w, V, E, T, C, cut):
    labels, ranks, data = positions(p,w,V)
    n, m = len(w), len(ranks)
    scalar = [0]*len(V)
    gamma = [0]*n
    hidden = [[0]*m for _ in ALPHABET]
    det = [[0]*m for _ in range(m)]
    two = marked = residual = derivative = strict = configurations = unmarked = 0
    extra_constants = {}
    hidden_gamma = [0]*15
    resultants = [[0]*15 for _ in ALPHABET]

    def numeric(value,weight):
        # Count prime powers without approximating logarithms.
        nonlocal two
        v = abs(value)
        need(1<=v<=600, "coefficient size")
        k=2
        while v>1:
            if v%k:
                k+=1
                continue
            if k==2:
                two+=weight
            else:
                extra_constants[k]=extra_constants.get(k,0)+weight
            v//=k

    def relation(J, c):
        need(len(J)==len(c)==len(set(J))==3 and integers(J+c), "triple")
        need(all(0<=j<len(V) for j in J) and all(1<=abs(a)<=100 for a in c), "weights")
        for coord in zip(*(V[j] for j in J)):
            need(sum(x*y for x,y in zip(coord,c))==0, "linear dependence")

    def multiply(j, point, power, omit=(), tangent=False):
        """Include the quotient value or its first derivative to a signed power."""
        scalar[j] += power
        row = data[j]
        for k in row.split.difference(omit):
            if k not in labels:
                hidden[k][point] += power
            else:
                for t,letter in enumerate(labels):
                    if k==letter and not (tangent and t==point):
                        need(t != point, "self determinant")
                        det[point][t] += power
        for t in row.extra:
            need(t != point, "residual self determinant")
            det[point][t] += power

    constraints = []
    for u,v,J,c in C:
        relation(J,c)
        constraints.append(restriction(u,v,J,c,data,ranks,n))

    need(len(set(constraints))==len(constraints), "repeated comparison")
    for term in E:
        weight = term[-1]
        need(type(weight) is int and weight!=0, "equation multiplier")
        if term[0] == "m":
            _,j,g,_ = term
            need(integers([j,g]) and 0<=j<len(V) and 0<=g<n, "mark equation")
            size = abs(data[j].value[g])
            need(size and all(5*g not in ranks[t] for t in data[j].extra), "visible mark")
            multiply(j,g,weight)
            gamma[g] -= weight
            numeric(size,-weight)
            marked += 1
        elif term[0] == "h":
            # Use the pair of evaluations, counting repeated roots twice.
            _,j,s,_ = term
            need(len(s)==1 and s in ALPHABET, "split")
            h = ALPHABET.index(s)
            need(p[h]=='2' and h not in labels and type(j) is int and 0<=j<len(V), "unmarked quadratic")
            val = sum(V[j][int(i)-1] for i in LABELS[h])
            need(val and h not in data[j].split, "visibility")
            hidden_gamma[h] -= weight
            numeric(val,-2*weight)
            scalar[j] += 2*weight
            for k in data[j].split:
                if k not in labels:
                    resultants[h][k] += weight
            for k,pos in enumerate(labels):
                if pos in data[j].split:
                    hidden[h][k] += weight
            for k in data[j].extra:
                hidden[h][k] += weight
            unmarked += 1
        else:
            kind,J,c,s,u,_ = term
            need(kind=="r" and integers([s,u]) and 0<=s<3, "root equation")
            relation(J,c)
            need(u in data[J[s]].extra, "wrong residual root")
            # A shared zero of all three reduced forms can only come from
            # their residual roots. Test each possible position of u.
            other = [k for k in range(3) if k!=s]
            for x in ranks[u]:
                need(any(all(x not in ranks[t] for t in data[J[k]].extra) for k in other),
                     "possible common residual zero")
            common = {i for i in range(15) if all(i in data[j].split for j in J)}
            for k, e in zip(other, (weight,-weight)):
                multiply(J[k],u,e,common)
                numeric(c[k],e)
            residual += 1

    for term in T:
        weight = term[-1]
        need(type(weight) is int and weight>0, "inequality multiplier")
        if term[0]=="der":
            _,g,J,c,q,h,l,_ = term
            relation(J,c)
            need(integers([g,q,h,l]) and 0<=g<n and {q,h} < {0,1,2} and q!=h, "derivative")
            need(l in (-1,3-q-h), "opponent")
            signs = []
            for j,a in zip(J,c):
                row = data[j]
                need(not row.value[g] and all(5*g not in ranks[t] for t in row.extra),
                     "zero need not be simple")
                # Continue the sign from the preceding visible sample. Each
                # removed mark up to and including g contributes one flip.
                left = max(i if i<g else i-n for i,x in enumerate(row.value) if x)
                signs.append(a*row.value[left%n]*(-1)**(g-left+int(left<0)))
            need(all(signs[i]*signs[q]<0 for i in range(3) if i!=q), "derivative signs")
            # Drop just the vanishing linear factor. A second mark in its
            # class contributes the same factor to all three terms.
            for k in ([h] if l<0 else [h,l]):
                for i,e in [(q,weight), (k,-weight)]:
                    multiply(J[i],g,e,tangent=True)
                    numeric(c[i],e)
            if l<0:
                strict += 1
            else:
                two -= 2*weight
            derivative += 1
        else:
            a,b,c,d,u,v,_ = term
            need(integers(term) and u in (0,1) and v in (0,1) and u+v, "quadruple")
            configurations += orders((a,b,c,d),ranks,n,constraints)
            for on,x,y in [(u,b,d),(v,d,b)]:
                if on:
                    det[a][c] += weight
                    det[b][d] += weight
                    det[a][x] -= weight
                    det[c][y] -= weight
            if u==v:
                two -= 2*weight
            else:
                strict += 1

    # Test the extra weak hypothesis by multiplying powers of the
    # squared lengths. The total must agree with a product of ones.
    s,t,j,k,b,mult = cut
    h = ALPHABET.index(s)
    need(s in 'FHIJLNO' and p[h]=='2' and h not in labels, "unmarked split")
    need(integers(cut[1:]) and mult>0 and len(set((t,j,k)))==3, "cut")
    need(0<=min(t,j,k) and max(t,j,k)<n, "mark positions")
    two += b*mult
    hidden[h][j] += mult
    hidden[h][t] -= mult
    det[k][t] += 2*mult
    det[j][k] -= 2*mult
    need(strict, "no strict inequality")
    need(not any(extra_constants.values()), "prime exponents")
    need(not any(hidden_gamma), "hidden amplitudes")
    need(all(resultants[i][j]+resultants[j][i]==0 for i,j in combinations(range(15),2)),
         "uncancelled resultant")
    need(not any(scalar+gamma+[two]), "uncancelled constants")
    need(not any(any(row) for row in hidden), "uncancelled quadratic values")
    need(all(det[i][j]+det[j][i]==0 for i,j in combinations(range(m),2)),
         "uncancelled determinant")
    return (len(V),m-n,marked,residual,unmarked,len(T)-derivative,derivative,
            strict,len(T)-strict,len(C),configurations)


def verify(rows, records):
    covered, stats, pairs = set(), [], {}
    for i,p,w,members,V,E,T,C,cut in records:
        need(type(i) is int and 1<=i<=len(rows) and list(rows[i-1])==[p,w], "row")
        group = images(p,w)
        ids = [k for k,(q,x) in enumerate(rows,1) if q==p and x in group]
        need(integers(members) and members==ids and i in ids, "class membership")
        if i not in pairs:
            need(covered.isdisjoint(ids), "overlap")
            covered.update(ids)
        pairs.setdefault(i,[]).append(cut)
        stats.append((i,w,*cut[-2:],*check(p,w,V,E,T,C,cut)))
    need(pairs, "empty input")
    for cuts in pairs.values():
        need(len(cuts)==2, "missing bound")
        a,b = sorted(cuts, key=lambda t:t[4])
        need([a[4],b[4]] in [[1,4],[2,2]], "bound exponents")
        need(a[:2]==b[:2] and a[2:4]==b[2:4][::-1], "triangle indices")
        # 1/2 < (1-1/4)^2, so the first length exceeds the sum of the others.
        need(8 < (4-1)**2 if a[4]==1 else 1+1<=2, "triangle")
    return sorted(covered),stats


if __name__=="__main__":
    base = Path(__file__).resolve().parents[1]/"data"
    if len(sys.argv) not in (1,3):
        raise SystemExit("Usage: python3 -B code/second.py [INPUT CERTIFICATES]")
    source, cert = map(Path,sys.argv[1:]) if len(sys.argv)==3 else (base/"survivors.txt",base/"residual.jsonl")
    rows = [s.split() for s in source.read_text(encoding="ascii").splitlines()]
    records = [json.loads(s) for s in cert.read_text(encoding="ascii").splitlines()]
    covered, stats = verify(rows,records)
    print("row word bound multiplier contrasts roots marks residuals unmarked quadruples derivatives strict weak comparisons configurations")
    for row in stats:
        print(*row)
    print("Covered:",covered)
