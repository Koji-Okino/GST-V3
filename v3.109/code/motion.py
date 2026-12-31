"""Recompute 11 and 12 root routes, record every deletion and the unpruned last case."""
import limit
from local import E, D, P, LINEAR, marks, rays, extend, prune
from eleven import patterns, ORDER, ROOT
from itertools import product
from pathlib import Path
from collections import Counter
import csv,sys,hashlib

def read(file):
    with (ROOT/file).open(encoding='ascii',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')

def reflect(w):
    return ''.join(w[i] for i in (1,0,2,5,6,3,4,8,7))

def tab(*items): return '\t'.join(map(str,items))

def save(out,name,lines):
    (out/(name+'.tsv')).write_bytes(('\n'.join(lines)+'\n').encode('ascii'))

def inputs(m):
    if m==11:
        for r in read('results/remaining138.tsv'):
            assert r['status']=='free'
            yield r['motion_'+ORDER],int(r['epsilon']),r['full']
        return
    assert m==12
    for ep,allowed in enumerate(patterns()):
        for v in product(*(range(D[x]+1) for x in ORDER)):
            if sum(v)!=12 or (ep and v[2]!=1): continue
            partial={x for x,t in zip(ORDER,v) if D[x]==2 and t==1 and not (ep and x=='F')}
            if any(partial.issubset(s) for s in allowed):
                yield ''.join(map(str,v)),ep,''.join(x for x,t in zip(ORDER,v) if t==2)

def run(out,m):
    words = {}
    for w,ep,f in inputs(m):
        assert w not in words and len(w)==9 and sum(map(int,w))==m
        assert ep in (0,1) and (not ep or w[2]=='1')
        assert all(0<=int(x)<=D[y] for x,y in zip(w,ORDER))
        assert f==''.join(y for x,y in zip(w,ORDER) if x=='2')
        words[w] = ep,f
    assert all(words[reflect(w)][0]==v[0] for w,v in words.items())
    reps = {w for w in words if w<=reflect(w)}
    fixed = sorted(w for w in reps if w==reflect(w))
    print('m =',m,len(words),'inputs,',len(reps),'classes. Fixed:',*fixed)
    if m==11:
        assert (len(words),len(reps),fixed)==(138,70,['111020222','111222200'])
        reps.remove('111222200')
    else: assert (len(words),len(reps),len(fixed))==(140,74,8)
    log = [tab('word','stage','index','round','test','mark_or_e','target','span_rows')]
    steps = [tab('word','stage','cut','incoming','quota','A','B','outgoing','sha256_incoming')]
    summary = [tab('word','mirror','cuts','allmarks','zero','counts')]
    counts,depths = Counter(),Counter()
    for r in read('data/routes%d.tsv'%m):
        w,cuts,zero = (r[k] for k in ('word','cuts','zero'))
        reps.remove(w)
        ep = words[w][0]
        ys,roots,quota = marks(ep,w)
        am=int(r.get('allmarks','0'))
        assert am in (0,1)
        if am: roots+=tuple(x+'1' for x in 'AB' if x not in ys)
        V = rays(ys,roots,quota)
        ps,hist = [],[]
        assert cuts=='_' or (set(cuts)<=set('123456') and len(cuts)==len(set(cuts)))
        for stage,ch in enumerate('0'+cuts.strip('_')):
            if stage:
                p = LINEAR[int(ch)-1]
                V = extend(V,ys,roots,quota,p,len(ps))
                ps.append(p)
            V = sorted(V)
            sha = hashlib.sha256(''.join(tab(*v)+'\n' for v in V).encode('ascii')).hexdigest()
            initial = len(V)
            by = Counter()
            def record(i,cycle,t,*args):
                by[t]+=1
                log.append(tab(w,stage,i,cycle,t,*args,*(['-']*(3-len(args)))))
            V = prune(ep,ys,roots,quota,V,ps,record)
            assert initial==len(V)+sum(by.values())
            steps.append(tab(w,stage,ch,initial,by['quota'],by['A'],by['B'],len(V),sha))
            counts.update(by)
            counts['in']+=initial
            counts['out']+=len(V)
            hist.append(str(initial)+'/'+str(len(V)))
        a,y = zero.split('.')
        loc = 4+roots.index(a)*len(ys)+ys.index(y)
        assert all(v[loc]==0 for v in V), (w,zero,hist)
        depths[len(ps)]+=1
        summary.append(tab(w,reflect(w),cuts,am,zero,','.join(hist)))
    print(len(steps)-1,'stages.',sorted(counts.items()))
    print('Routes by number of cuts:',sorted(depths.items()))
    print(len(summary)-1,'routes: specified contact absent on every final column.')
    save(out,'deletions%d'%m,log)
    save(out,'stages%d'%m,steps)
    save(out,'checked%d'%m,summary)
    header=tab('epsilon','motion_'+ORDER,'full','representative')
    def entry(w):return tab(words[w][0],w,words[w][1],min(w,reflect(w)))
    keep = {w for w in words if min(w,reflect(w)) in reps}
    for a in sorted({(e,len(f)) for e,f in words.values()}):
        group = {w for w,(e,f) in words.items() if (e,len(f))==a}
        print('epsilon,full',*a,'inputs',len(group),'classes',sum(w<=reflect(w) for w in group),
              'left',len(group&keep),'classes',len(group&reps))
    if m==12:
        assert (len(keep),len(reps))==(59,32)
        save(out,'initial12',[header]+[entry(w) for w in words])
        save(out,'remaining59',[header]+[entry(w) for w in words if w in keep])
        print('At most 59 vectors, 32 classes. Fixed:',*sorted(keep&set(fixed)))
        return
    assert not reps and len(summary)==70
    w='111222200'
    assert words[w]==(1,'HIJL')
    ys,roots,quota = marks(1,w)
    V = rays(ys,roots,quota)
    hist=[len(V)]
    for depth,p in enumerate(LINEAR[4:]):
        V=extend(V,ys,roots,quota,p,depth)
        hist.append(len(V))
    assert hist==[47,50,62]
    tags = list(P[1:])+[c+'.'+y for c in roots for y in ys]+list(LINEAR[4:])
    cols = [tab(*tags)]
    pos=[0,0]
    for v in sorted(V):
        z = dict(zip(tags,v,strict=True))
        assert not any(v[:4])
        assert 0<=z['G1.I']<=min(z['G1.H'],2*z['G1.B'])
        assert 0<=z['M1.I']<=2*z['M1.B']
        for j,c in enumerate(('G1.I','M1.I')): pos[j]+=int(z[c]>0)
        cols.append(tab(*v))
    assert pos==[6,4]
    save(out,'square62',cols)
    print(w,'unpruned',*hist,'positive G.I and M.I:',*pos)
    print('All local inequalities verified. The last cancellation is proved in Section 5.')

if __name__=='__main__':
    if len(sys.argv)!=2: raise SystemExit('Usage: python -B code/motion.py OUTPUT_DIRECTORY')
    for m in (11,12): run(Path(sys.argv[1]),m)
