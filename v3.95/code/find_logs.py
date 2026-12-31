"""Rediscover the row 19, 44 and 50 certificates from the input words."""
import limit
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from logs import derivative, ROOT, branch_arcs, check, dist, ordered, system, verify
from moment import orbit
from search import solve, system as contrasts


def candidates(arcs, n, side):
    """Keep orientations up to cyclic rotation."""
    for ids in combinations(range(len(arcs)), 4):
        first, *rest = ids
        for j,k,l in permutations(rest):
            q = [first,j,k,l]
            if ordered(q, arcs, n, side):
                yield tuple(q)
                break


def inequalities(quads):
    # Each tuple gives two strict forms and their sum minus two.
    forms, keys = [Counter({'one': 1})], [None]
    for i,j,k,l in quads:
        a = Counter({dist(i,k):1, dist(j,l):1, dist(i,j):-1, dist(k,l):-1})
        b = Counter({dist(i,k):1, dist(j,l):1, dist(i,l):-1, dist(j,k):-1})
        both = a.copy()
        both.update(b)
        both['one'] = -2
        forms.extend([a,b,both])
        keys.extend((i,j,k,l,u,v) for u,v in [(1,0),(0,1),(1,1)])
    return forms, keys


def recover(forms, ids):
    columns = {}
    for j,i in enumerate(ids):
        for k,a in forms[i].items():
            if a:
                columns.setdefault(k,{})[j] = a
    v = solve(list(columns.values()),len(ids))
    if v:
        if v[-1] < 0:
            v = [-x for x in v]
        assert all(sum(v[j]*a for j,a in c.items())==0 for c in columns.values())
    return v


def search(p, w, V, side):
    E, arcs = system(p,w,V)
    if side:
        branch_arcs(w,V,arcs,side)
    P = list(candidates(arcs,len(w),side))
    if side:
        P.sort()
    forms, keys = inequalities(P)
    if w=='AGkbloFFolM':
        # Generate both strict comparisons and AM-GM for each dependence.
        for J,v,q in [([0,3,8],[-1,-1,1],1),([0,7,8],[-2,-1,1],1),([3,7,8],[-2,1,1],0)]:
            h,l=[i for i in range(3) if i!=q]
            for x,y in [(h,-1),(l,-1),(h,l)]:
                key=('der',8,J,v,q,x,y)
                forms.append(derivative(p,w,V,(*key,1)))
                keys.append(key)
    all_rows = E+forms
    ix = {}
    rr,cc,val = [],[],[]
    for j,q in enumerate(all_rows):
        names = list(q)
        if j<len(E):
            names.remove('one')
            names.insert(2,'one')
        for k in names:
            if q[k]:
                rr.append(ix.setdefault(k,len(ix)))
                cc.append(j)
                val.append(q[k])
    U = sp.coo_matrix((val,(rr,cc)),shape=(len(ix),len(all_rows))).tocsc()
    ne = len(E)
    A = sp.hstack([U,-U[:,:ne]])
    # Include a constant strict test, with no weight retained in output.
    strict = [int(k is None or (k[-1]==-1 if k[0]=="der" else sum(k[-2:])==1)) for k in keys]
    norm = np.r_[np.zeros(ne),strict,np.zeros(ne)]
    for seed in range(5):
        cost = 1+np.random.default_rng(seed).random(A.shape[1])*.3
        sol = linprog(cost,A_eq=sp.vstack([A,norm]),b_eq=np.r_[np.zeros(len(ix)),1.])
        if not sol.success:
            continue
        x = sol.x[:U.shape[1]].copy()
        x[:ne] -= sol.x[U.shape[1]:]
        ids = [j for j,a in enumerate(x) if abs(a)>1e-10]
        if ne in ids:
            continue
        ray = recover(all_rows,ids)
        if not ray or any(a<=0 for j,a in zip(ids,ray) if j>=ne):
            continue
        weights = [[j,a] for j,a in zip(ids,ray) if j<ne]
        terms = [[*keys[j-ne],a] for j,a in zip(ids,ray) if j>ne]
        check(p,w,V,weights,terms,side)
        print(w,side,len(P),'cyclic quadruples,',len(weights),'equations,',len(terms),'inequalities.')
        return weights,terms
    raise ValueError('No exact ray recovered for '+w)


def main(output):
    rows = [s.split() for s in (ROOT/'data/survivors.txt').read_text().splitlines()]
    records = []
    for i in (19,44,50):
        p,w = rows[i-1]
        V = [list(b) for b in contrasts(p,w,len(w)-1,1,2,True)]
        if i==44:
            wm,tm = search(p,w,V,-1)
            wp,tp = search(p,w,V,1)
            W,T = [wm,wp],[tm,tp]
        else:
            W,T = search(p,w,V,0)
        images = orbit(p,w)
        covered = [k for k,(q,u) in enumerate(rows,1) if p==q and u in images]
        records.append([i,p,w,covered,V,W,T])
    print('Covered rows:',sorted(verify(rows,records)))
    with output.open('x',encoding='ascii',newline='\n') as f:
        for rec in records:
            print(json.dumps(rec,separators=(',',':')),file=f)


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python3 -B code/find_logs.py NEW_FILE')
    main(Path(sys.argv[1]))
