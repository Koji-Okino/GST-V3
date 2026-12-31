"""Exact lower witnesses, extremal envelopes and the attainable spectrum."""
from boxes import *
from verify_counts import minima
fixed=[(i,) for i in old.FIXED if i!=20]
rest=[(i,) for i in old.FIXED if i>20]
assert len(fixed)==46 and len(rest)==26
catalogue={tuple(sorted(s-old.I)) for s in old.F}
def violations(lab,L=6):
    assert len(lab)==len(set(lab))==45 and all(type(z)==int and 0<=z<1<<L for z in lab)
    return frozenset(j for j,c in enumerate(old.CELLS)
                     if len({lab[t]%(1<<(len(c)-1).bit_length()) for t in c})<len(c))

def endpoints(v):
    return tuple(j for j in sorted(active) if V[j]<=v)
samples=load('examples/records.json')
labels={(j,):old.ROWS[j]['labels'] for j in active}
for r in samples:
    a=tuple(r['ids'])
    assert a not in labels and len(a)>1
    labels[a]=r['labels']
bad={a:violations(lab,7 if a==(20,) else 6) for a,lab in labels.items()}
assert all(endpoints(v)==a for a,v in bad.items())
assert all(tuple(j for j,w in enumerate(V) if w<=v)==a for a,v in bad.items())
assert all(bad[(j,)]==V[j] for j in active)
assert all(sorted(bad[tuple(r['ids'])])==r['failures'] for r in samples)
assert len(samples)==33
templates=[tuple(map(tuple,ts)) for ts in load('examples/templates.json')]
def flatten(f):
    return tuple(a for k in groups for a in f[k])

def verify_edges(edges):
    # With singleton witnesses in place, 17 further cells are necessary.
    assert len(edges)==45 and all(not old.I&e for e in edges)
    n,ss,nodes=minima(edges)
    assert n==17 and len(ss)==204 and set(ss)==catalogue
    return nodes
def verify_recipe(t):
    assert len(t)==19 and len(set(sum(t,())+tuple(old.FIXED)))==len(sum(t,()))+47
    assert all(len(a) and a in bad for a in t)
    return verify_edges([bad[a] for a in list(t)+rest])

def menu(a):
    # Each replacement must preserve all successful cells.
    d={}
    for b in sorted(bad):
        if bad[b]<=bad[a]:d.setdefault(len(b),b)
    assert d[len(a)]==a and 1 in d
    return d

def realize(ts):
    table={():()}
    for a in ts:
        step={}
        for n,b in menu(a).items():
            for s,t in table.items():
                key=join(s,() if n==1 else (n,))
                step.setdefault(key,t+(b,))
        table=step
    return table

def recipes():
    out={}
    for i,t in enumerate(templates):
        for s,row in realize(t).items():
            out.setdefault(s,(i,row))
    return out

def six_cost(row):return sum(len(bad[a]) for a in list(row)+fixed)
def odd(d):
    p=(d&-d).bit_length()-1
    return d>>p,p

def main():
    data,families,_=compute(False)
    assert len(set(map(flatten,families)))==len(families)==128
    print('PASS',len(samples),'new records and',len(active),'active dictionary witnesses')
    stats=[]
    for t in templates:
        nodes=verify_recipe(t)
        d=dict(side_sizes=[len(a) for a in t],menus=[sorted(menu(a)) for a in t],
               degree=weight(t),shapes=len(realize(t)),six_cost=six_cost(t),hitting_nodes=nodes)
        stats.append(d)
        print('template',d['degree'],d['shapes'],d['menus'])
    rec=recipes()
    assert sorted(rec)==data['shape_list']
    hist=Counter(prod(g) for g in rec)
    levels=defaultdict(set)
    for d in hist:
        m,e=odd(d)
        levels[m].add(e)
    assert all(s==set(range(1+max(s))) for s in levels.values())
    bounds={k:max(v) for k,v in sorted(levels.items())}
    assert bounds=={1:18,3:17,5:17,9:15,15:15,25:15,27:13,45:13,75:13,125:12}
    assert len(rec)==1225 and len(hist)==158
    print('PASS all shapes, degrees and bounds',bounds)
    for g,(i,row) in rec.items():
        assert shape(row)==g and all(bad[a]<=bad[b] for a,b in zip(row,templates[i]))
        assert len(set(sum(row,())+tuple(old.FIXED)))==len(sum(row,()))+47
        ids=list(old.FIXED)+[a[0] for a in row]
        assert old.unrank(old.rank(ids))==sorted(ids)
    by_n={}
    for n in sorted({len(g) for g in rec}):
        ds=[prod(g) for g in rec if len(g)==n]
        by_n[n]=dict(count=len(ds),degrees=len(set(ds)),smallest=min(ds),largest=max(ds))
    assert sum(r['degrees'] for r in by_n.values())==621
    # An envelope merges actual failure sets position by position. If
    # even these larger sets cover, every original member covers.
    buckets=defaultdict(list)
    for f in families:
        row=flatten(f)
        assert all(a in labels for a in row)
        assert weight(row)==819200
        assert len(set(sum(row,())+tuple(old.FIXED)))==len(sum(row,()))+47
        buckets[(f['T0'],f['Q4'])].append(row)
    assert len(buckets)==8
    checks=[]
    for key,rs in sorted(buckets.items()):
        assert len(rs)==16
        edges=[set().union(*(bad[a] for a in col)) for col in zip(*rs)]
        nodes=verify_edges(edges+[bad[j] for j in rest])
        checks.append(dict(key=key,members=len(rs),hitting_nodes=nodes))
    maxhist=Counter(shape(flatten(x)) for x in families)
    assert sorted(maxhist.values())==[64,64]
    print('PASS 8 envelopes of 16 extremal families, 17 further cells and 204 winners each')
    print('Maximizing shapes',dict(maxhist))
    emit('data/lower.json',dict(templates=stats,envelopes=checks,odd_exponents=bounds,
         degrees_by_ambiguity=by_n,shapes_per_degree=dict(hist),
         extremal_shapes=[[s,n] for s,n in sorted(maxhist.items())]))
    emit('data/families.json',[flatten(f) for f in families])
    if '--all' in sys.argv:
        for f in families:verify_recipe(flatten(f))
        print('PASS 128 individual hitting-set computations')

if __name__=='__main__':main()
