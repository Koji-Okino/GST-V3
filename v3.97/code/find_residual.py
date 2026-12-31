"""Rebuild the determinant certificates from two representative input words."""
import limit
from collections import Counter
from itertools import product, combinations, permutations
from pathlib import Path
import json
import math
import sys

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from residual import Chart, ROOT, orbit, verify


N = 2
def contrasts(p,w):
    raw = (b for b in product(range(-N,N+1),repeat=5)
           if not sum(b) and math.gcd(*b)==1 and next((x for x in b if x),0)>0)
    out = []
    for b in sorted(raw,key=lambda b:(sum(map(abs,b)),b)):
        try:
            t = Chart(p,w,[b])
        except AssertionError:
            continue
        if len(t.roots[0])<=5:
            out.append(list(b))
    return out


def triples(V):
    for J in combinations(range(len(V)),3):
        for a,b in combinations(range(4),2):
            c = [V[i][a]*V[j][b]-V[i][b]*V[j][a]
                 for i,j in zip(J[1:]+J[:1],J[2:]+J[:2])]
            if not any(c):
                continue
            if all(c) and all(sum(V[i][k]*u for i,u in zip(J,c))==0 for k in range(5)):
                yield list(J),[x//math.gcd(*c) for x in c]
            break


def comparisons(chart):
    pairs = {}
    for J,c in triples(chart.V):
        for i,j in permutations(J,2):
            for u,v in product(chart.roots[i],chart.roots[j]):
                try:
                    chart.compare(u,v,J,c)
                except AssertionError:
                    continue
                pairs[u,v] = [u,v,J,c]
    return pairs


def required(chart,pairs,terms):
    # Retain only comparisons used for a quadruple in the chosen support.
    used = set()
    for t in terms:
        if t[0]=='der':
            continue
        chart.pairs = set()
        q = t[:4]
        if chart.cyclic(q):
            continue
        for k in range(4):
            p = q[k],q[(k+1)%4]
            if p in pairs:
                chart.pairs = {p}
                if chart.cyclic(q):
                    used.add(p)
                    break
        else:
            raise ValueError('Missing strict comparison')
    return [pairs[p] for p in sorted(used)]


def available(chart, derivatives):
    # Marker, residual, quadruple and derivative records are ordered separately.
    M,R,Q,D = [],[],[],[]
    for j,f in enumerate(chart.val):
        M.extend(['m',j,g] for g,a in enumerate(f) if a)
    for J,c in triples(chart.V):
        for s,j in enumerate(J):
            for u in chart.roots[j]:
                key = ['r',J,c,s,u]
                try:
                    chart.equation(key)
                except AssertionError:
                    continue
                R.append(key)
        if derivatives:
            for g in range(chart.n):
                for q in range(3):
                    h,l = [k for k in range(3) if k!=q]
                    try:
                        chart.inequality(['der',g,J,c,q,h,l])
                    except AssertionError:
                        continue
                    D.extend([['der',g,J,c,q,h,-1], ['der',g,J,c,q,l,-1],
                              ['der',g,J,c,q,h,l]])
                    break
    for i,*tail in combinations(range(len(chart.arcs)),4):
        for j,k,l in permutations(tail):
            try:
                chart.inequality([i,j,k,l,1,0])
            except AssertionError:
                continue
            Q.extend([i,j,k,l,u,v] for u,v in ((1,0),(0,1),(1,1)))
            break
    H=[['h',j,S] for S in 'FHIJLNO' if S not in chart.w for j in range(len(chart.V)) if S not in chart.invis[j]]
    return M+R+H,Q+D


# Sparse integer recovery as in GST v3.94 and v3.95.
def primitive(row):
    return {i:x//g for g in [math.gcd(*row.values())] for i,x in row.items() if x}
def solve(rows,n):
    # Greedy sparse elimination of a homogeneous system. Return a primitive integer ray.
    nonzero=set(range(n));pivots=[]
    rows=[primitive(row) for row in rows if row]
    while rows:
        t=min(range(len(rows)),key=lambda j:len(rows[j]))
        eq=rows.pop(t)
        i=min(eq,key=lambda i:abs(eq[i]))
        pivots.append((i,eq))
        nonzero.remove(i)
        b=eq[i]
        new=[]
        for row in rows:
            if i in row:
                a=row[i]
                vals={j:v*b for j,v in row.items()}
                for j,v in eq.items():
                    vals[j]=vals.get(j,0)-v*a
                row=primitive(vals)
            if row:new.append(row)
        rows=new
    if len(nonzero)!=1:return
    vals=[0]*n
    vals[nonzero.pop()]=1
    for i,row in reversed(pivots):
        q=-sum(vals[j]*v for j,v in row.items())
        b=row[i]; g=math.gcd(q,b)
        if b<0:g=-g
        if b!=g:vals=[v*(b//g) for v in vals]
        vals[i]=q//g
    if next(v for v in vals if v)<0:vals=[-v for v in vals]
    return vals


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


def search(chart, derivatives):
    equations,terms = available(chart,derivatives)
    E = [chart.equation(key) for key in equations]
    T = [chart.inequality(key) for key in terms]
    forms = E + [Counter({'one':1})] + [q for q,_ in T]
    ix = {}
    rr,cc,val = [],[],[]
    ne = len(E)
    for j,row in enumerate(forms):
        names = list(row)
        if j<ne and equations[j][0]=='m':
            names.remove('one')
            mark = ('mark',equations[j][2])
            names.remove(mark)
            names.insert(1,mark)
            names.append('one')
        elif j<ne and equations[j][0]=='r':
            names.sort(key=lambda k: 0 if k=='one' else {'scalar':1,'hidden':2,'d':3,'prime':4}[k[0]])
        for name in names:
            if row[name]:
                rr.append(j)
                cc.append(ix.setdefault(name,len(ix)))
                val.append(row[name])
    U = sp.coo_matrix((val,(rr,cc)),shape=(len(forms),len(ix))).tocsr().T
    A = sp.hstack([U,-U[:,:ne]])
    norm = np.r_[np.zeros(ne),1,[int(x) for _,x in T],np.zeros(ne)]
    for seed in range(7):
        cost = 1+np.random.default_rng(seed).random(A.shape[1])*.3
        sol = linprog(cost,A_eq=sp.vstack([A,norm]),b_eq=np.r_[np.zeros(len(ix)),1.])
        if not sol.success:
            break
        x = sol.x[:U.shape[1]].copy()
        x[:ne] -= sol.x[U.shape[1]:]
        ids = [j for j,a in enumerate(x) if abs(a)>1e-9]
        if ne in ids:
            continue
        ray = recover(forms,ids)
        if not ray or any(a<=0 for j,a in zip(ids,ray) if j>=ne):
            continue
        weights = [[*equations[j],a] for j,a in zip(ids,ray) if j<ne]
        used = [[*terms[j-ne-1],a] for j,a in zip(ids,ray) if j>ne]
        return weights,used
    raise ValueError('No exact certificate recovered')



def main(output):
    rows = [s.split() for s in (ROOT/'data/survivors.txt').read_text().splitlines()]
    records = []
    for i in (3,16):
        p,w = rows[i-1]
        V = contrasts(p,w)
        chart = Chart(p,w,V)
        pairs = comparisons(chart)
        E,T = search(chart,True)
        words = orbit(p,w)
        members = [j for j,(q,x) in enumerate(rows,1) if q==p and x in words]
        record = [i,p,w,members,V,E,T,required(chart,pairs,T)]
        records.append(record)
    covered,stats = verify(rows,records)
    for s in stats:
        print(*s)
    print('Covered:',covered)
    with output.open('x',encoding='ascii',newline='\n') as f:
        for r in records:
            print(json.dumps(r,separators=(',',':')),file=f)


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python3 -B code/find_residual.py OUTPUT.jsonl')
    main(Path(sys.argv[1]))
