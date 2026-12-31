"""Second verifier for the determinant certificates.

Use integer exponent balances and enumerate the possible weak orders of the
points in each four-point inequality. The two extra strict comparisons in
the split case are the mathematical lemmas of the paper.
"""
import limit
from itertools import combinations, product
import json
from pathlib import Path
import sys
from typing import NamedTuple
from second import ABC, images, integers, need


class Data(NamedTuple):
    values: list       # signed visible coefficients, zero at removed marks
    hidden: list       # classes contributing two further roots
    poles: list        # all explicit linear factors, including forced roots


def reconstruct(p, w, vectors):
    n = len(w)
    labels = [ABC.index(c.upper()) for c in w]
    need(len(p) == 15 and set(p) <= set('012') and sum(map(int,p)) == 19, 'profile')
    delta = [int(d)-labels.count(i) for i,d in enumerate(p)]
    need(set(delta) <= {0,2}, 'missing pairs')
    # Choose an affine cut just before 0. The sign of the quotient at a
    # sample changes once per removed real factor strictly to its right.
    arcs = [(i,i) for i in range(n)]
    data, equations = [], []
    for j,b in enumerate(vectors):
        need(integers(b) and len(b)==5 and any(b) and not sum(b), 'contrast vector')
        s = list(b) + [x+y for x,y in combinations(b,2)]
        vals = [s[m] if c.isupper() else -s[m] for m,c in zip(labels,w)]
        need(all(abs(t) <= 2 for t in vals), 'coefficient magnitude')
        hidden = [i for i in range(15) if delta[i] and not s[i]]
        poles = [i for i,t in enumerate(vals) if not t]
        degree = 9-len(poles)-2*len(hidden)
        visible = [(i,t*(-1)**sum(k>i for k in poles)) for i,t in enumerate(vals) if t]
        need(len(visible)>=2 and degree>=0, 'visible samples')
        last,sign = visible[-1]
        sign *= (-1)**degree
        for i,t in visible:
            if t*sign < 0:
                poles.append(len(arcs))
                arcs.append((last,i))
                degree -= 1
            equations.append((j,i))
            last,sign = i,t
        need(degree == 0, 'residual degree')
        data.append(Data(vals,hidden,poles))
    return data, equations, arcs


def ranks(p,w,V,data,arcs,side):
    # Four interior slots per mark gap suffice for every weak order of
    # four entries, even if some coincide with one another or with marks.
    n = len(w)
    R = [[5*i] for i in range(n)]
    for i,j in arcs[n:]:
        need(i!=j, 'empty arc')
        R.append([(5*i+d)%(5*n) for d in range(1,5*((j-i)%n))])
    if side:
        need(side in (-1,1) and (p,w)==('110002122212122','AGNffNkbMii'), 'branch')
        # Pin the names used in the two comparison lemmas to the actual
        # root numbers. The final contrast is used in 2 V5 = V10 + V14.
        for j,b,spec in [
            (5, [1,0,0,0,-1], [(11,5,0),(12,1,2)]),
            (7, [0,1,-1,1,-1], [(14,10,1)]),
            (10,[1,-1,0,1,-1], [(18,8,0),(19,1,2)]),
            (11,[1,-1,1,0,-1], [(20,8,0)]),
            (14,[1,1,0,-1,-1], [(23,1,2),(24,5,7)])]:
            found = [(k,*arcs[k]) for k in data[j].poles if k>=n]
            need(V[j]==b and found==spec,'comparison hypothesis')
        R[14] = [u for u in R[14] if (u>=5)==(side<0)]
    return R


def ordered(ids,R,side,n):
    need(len(set(ids))==4 and all(0<=k<len(R) for k in ids), 'point tuple')
    count = 0
    for coords in product(*(R[k] for k in ids)):
        if side:
            seq = [coords[ids.index(k)] for k in (11,18,20) if k in ids]
            if any(a>=b for a,b in zip(seq,seq[1:])):
                continue
        need(len(set(coords)) == 4, 'possible collision')
        # Cut at the first of the four points and require forward travel.
        a,b,c,d = coords
        circumference = 5*n
        need((b-a)%circumference < (c-a)%circumference < (d-a)%circumference,
             'possible wrong cyclic order')
        count += 1
    need(count, 'empty order test')
    return count


def derivative(w,V,data,R,t):
    _,g,J,v,q,h,l,m = t
    need(integers([g,q,h,l,m]+J+v) and w=='AGkbloFFolM' and g==8, 'derivative mark')
    need(len(J)==len(v)==len(set(J))==3 and all(0<=j<len(V) for j in J), 'dependence')
    need(m>0 and all(abs(a) in (1,2) for a in v), 'derivative weights')
    need(q in range(3) and h in range(3) and q!=h and l in (-1,3-q-h), 'opponents')
    need(not any(sum(a*V[j][i] for a,j in zip(v,J)) for i in range(5)), 'linear relation')
    signs = []
    n = len(w)
    for j,a in zip(J,v):
        vals,_,poles = data[j]
        need(g in poles and all(5*g not in R[r] for r in poles if r!=g), 'simple zero')
        # Continue the sign from the preceding visible mark to just
        # after g. Each invisible mark flips it, including g itself.
        left = max(i if i<g else i-n for i,t in enumerate(vals) if t)
        signs.append(a*vals[left%n]*(-1)**(g-left+int(left<0)))
    need(all(signs[q]*x < 0 for i,x in enumerate(signs) if i!=q), 'derivative signs')
    return [(J[i],g,m*(int(i==q)-int(i==k)),abs(v[i]))
            for k in ([h] if l<0 else [h,l]) for i in (q,k)]


def check(p,w,V,W,T,side=0):
    data, eq, arcs = reconstruct(p,w,V)
    R = ranks(p,w,V,data,arcs,side)
    n = len(w)
    scales = [0]*len(V)
    marks = [0]*n
    pairs = [[0]*n for _ in ABC]
    distances = [[0]*len(R) for _ in R]
    twos = strict = deriv = orders = 0

    def factor(i,j,m):
        need(i!=j,'zero determinant')
        distances[i][j] += m

    # Accumulate the powers of all positive factors, treating a derivative
    # at mark g as a product with the one vanishing factor omitted.
    def value(j,g,m):
        vals,hidden,poles = data[j]
        scales[j] += m
        for k in hidden:
            pairs[k][g] += m
        for k in poles:
            if k!=g:
                need(5*g not in R[k],'determinant can vanish')
                factor(g,k,m)

    for e,m in W:
        need(integers((e,m)) and 0<=e<len(eq) and m, 'equation weight')
        j,g = eq[e]
        value(j,g,m)
        marks[g] -= m
        if abs(data[j].values[g])==2:
            twos -= m
    for t in T:
        if t[0]=='der':
            for j,g,m,a in derivative(w,V,data,R,t):
                value(j,g,m)
                if a==2:
                    twos += m
            deriv += 1
            if t[-2]<0:
                strict += 1
            else:
                twos -= 2*t[-1]
            continue
        i,j,k,l,u,v,c = t
        need(integers(t) and c>0 and u in (0,1) and v in (0,1) and u+v, 'term')
        orders += ordered((i,j,k,l),R,side,n)
        for enabled,a,b in [(u,j,l),(v,l,j)]:
            if enabled:
                factor(i,k,c)
                factor(j,l,c)
                factor(i,a,-c)
                factor(k,b,-c)
        if u==v:
            twos -= 2*c
        else:
            strict += 1
    need(strict, 'no strict term')
    need(not twos and not any(scales+marks), 'constants or scales')
    need(not any(any(row) for row in pairs), 'hidden quadratic factors')
    need(all(distances[i][j]+distances[j][i]==0 for i,j in combinations(range(len(R)),2)),
         'determinant powers')
    return len(W),len(T),strict,deriv,orders


def verify(rows,records,verbose=False):
    covered = {}
    for i,p,w,targets,V,W,T in records:
        need(type(i) is int and 1<=i<=len(rows) and tuple(rows[i-1])==(p,w), 'input row')
        group = images(p,w)
        ids = [k for k,(q,z) in enumerate(rows,1) if p==q and z in group]
        need(integers(targets) and targets==ids and i in ids and not covered.keys()&set(ids),
             'orbit')
        if i==44:
            need(len(W)==len(T)==2, 'missing branch')
            cases = [(-1,W[0],T[0]),(1,W[1],T[1])]
        else:
            cases = [(0,W,T)]
        for side,A,B in cases:
            result = check(p,w,V,A,B,side)
            if verbose:
                print(i, w, side, *result)
        covered.update(dict.fromkeys(ids,i))
    return covered


if __name__ == '__main__':
    base = Path(__file__).resolve().parents[1]/'data'
    source,cert = map(Path,sys.argv[1:]) if len(sys.argv)>1 else (base/'survivors.txt',base/'logs.jsonl')
    rows = [s.split() for s in source.read_text(encoding='ascii').splitlines()]
    records = [json.loads(s) for s in cert.read_text(encoding='ascii').splitlines()]
    print('row word side equations inequalities strict derivatives ordered_configurations')
    covered = verify(rows,records,True)
    print('Covered:',sorted(covered))
