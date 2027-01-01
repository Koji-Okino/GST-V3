"""Author's tests. Run python -B check.py from the unpacked directory.
No prior archive, network access, input log or simulation cache required."""
import sys, json
from pathlib import Path
from itertools import permutations,product,combinations_with_replacement
from collections import Counter
import numpy as np
from forecast import *
from graphs import make,decode,relabel,certificate

assert __debug__, 'Assertions must be enabled'
def step(a):
    v=(a[:,:,None]&np.array([1,2,4],dtype=np.uint8))!=0
    s=v.sum(2,dtype=np.int16)[:,:,None]-v
    for i in (-2,-1,1,2):s+=np.roll(v,i,axis=1)
    v^=(s>=2)&(s<=4)
    return (v[:,:,0]+2*v[:,:,1]+4*v[:,:,2]).astype('uint8')

def table(p):
    return bytes.maketrans(bytes(range(8)),bytes(sum(p[i] for i in range(3) if d&(1<<i)) for d in range(8)))
PERM=[table(p) for p in permutations(Q)]
def canon(a):
    # All cyclic rotations, both directions, all six common lane names.
    b=bytes(a)
    def least(b):
        t=b+b
        return min(t[i:i+len(b)] for i in range(len(b)))
    return min(least(x.translate(p)) for x in (b,b[::-1]) for p in PERM)
def inputs(N):
    def gaps(sz,budget):
        if not sz:yield ();return
        for x in range(32,budget-32*(sz-1)+1,2):
            for rest in gaps(sz-1,budget-x):yield (x,)+rest
    for p in range(1+(N-26)//32):
        qs=[w for w in product(Q,repeat=p+1) if bytes(w)==min(bytes(w).translate(v) for v in PERM)]
        assert len(qs)==words(p+1)
        for D in gaps(p,N-26):
            for q in qs:yield q,D
def batch():
    N,k,h=120,20,30
    I=list(inputs(N));assert len(I)==745
    a=np.array([start(N,*z) for z in I],dtype='uint8')
    visible=np.arange(3-k,4+k)%N
    keep=np.ones(len(a),dtype=bool)
    mass=np.array([i.bit_count() for i in range(8)])
    saved=[];grid=[];tested=0;ongoing=[]
    for t in range(107):
        if t>h:keep=active.copy()
        
        win=a[:,visible]
        same=(win==win[0]).all(axis=1)
        eq=mass[win].sum(1)
        # A different visible mass at any observation refutes equivalence.
        assert np.all(same[keep]==(eq[keep]==eq[0]))
        keep&=same
        assert keep.sum()==count(N,k,t,t)
        active=keep.copy()
        ongoing.append([t,int(keep.sum())])
        if t==h:frozen=keep.copy()
        if t>=h:keep=frozen
        if t==h:
            initial=[i for i,j in zip(I,keep) if j]
            assert len(initial)==187
            assert Counter(remaining(list(map(int,x))) for x in a[keep])==spectrum(N,k,h)
        if t>=h:
            keys=[canon(row) for row in a[keep]]
            assert len(set(keys))==count(N,k,h,t)
            grid.append([t,len(set(keys))])
        saved.append(a.copy())
        a=step(a)
    for j,(q,D) in enumerate(I):
        T=20+sum(d-10 for d in D)
        for t in range(107):
            row=list(map(int,saved[t][j]))
            assert remaining(row)==max(0,T-t)
            for z in {t,min(t+3,106),106}:
                assert bytes(jump(row,z-t))==bytes(saved[z][j]),(j,t,z)
                tested+=1
            assert bytes(jump(row,10**12+1))==bytes(saved[105+(t%2==1)][j])
            tested+=1
    x,y=[I.index(((1,2,1),D)) for D in [(32,34),(34,32)]]
    assert canon(saved[43][x])!=canon(saved[43][y]) and bytes(saved[44][x])==bytes(saved[44][y])
    x,y=[I.index(((1,2),(d,))) for d in (32,34)]
    assert bytes(saved[20][x])==bytes(saved[22][y])
    return dict(N=N,k=k,h=h,inputs=len(I),compatible=len(initial),distinct=grid,continued=ongoing,remaining=spectrum(N,k,h),
                direct_forecast_comparisons=tested,frames=len(saved)*len(I),
                huge_offset=10**12+1,canonicalizations=len(grid)*len(initial))

def other():
    # Compare the formula with sets of states by literal updates, using
    # one fixed word per n. The word factor is checked separately in batch.
    inputs5=np.array(list(product(range(8),repeat=5)),dtype='uint8')
    lookup=step(inputs5)[:,2]
    runs=[];cases=0
    for N,k,h in [(60,17,0),(65,17,21),(81,22,18),(120,17,0),(130,19,25),
                  (157,20,6),(192,18,24),(120,20,74),(120,20,75)]:
        gaps=[D for q,D in inputs(N) if max(q)==1]
        a=np.array([start(N,[1]*(len(D)+1),D) for D in gaps],dtype='uint8')
        keep=np.ones(len(a),dtype=bool)
        for t in range(N+1):
            if t<=h:
                v=a[:,np.arange(3-k,4+k)%N]
                keep&=(v==v[0]).all(axis=1)
            if t==h:
                L,U=bounds(N,k,h)
                assert list(keep)==[not D or (D[0]>=L and sum(D)<=U) for D in gaps]
                ids={p:[i for i,D in enumerate(gaps) if keep[i] and len(D)==p] for p in range(1+(N-26)//32)}
            if t>=h:
                for p in range(1+(N-26)//32):
                    expected=1 if not p else 0
                    for r,b,A in profiles(N,k,h):
                        if p==r:expected=survivors(p,b,A,t)
                    assert len({bytes(a[i]) for i in ids[p]})==expected
                    cases+=1
            key=np.roll(a,2,axis=1).astype('uint16')
            for shift in (1,0,-1,-2):
                key*=8
                key+=np.roll(a,shift,axis=1)
            a=lookup[key]
        runs.append([N,k,h,len(gaps),int(keep.sum())])
    return dict(columns=['N','k','h','gap vectors','retained'],runs=runs,comparisons=cases)
def graph_checks():
    A=start(120,(1,2),(44,));B0=start(120,(1,),());Z=start(120,(1,2,4),(44,44))
    control=[]
    for row,t,d,expected in [(A,30,31,True),(A,31,31,False),(A,30,32,False),
                          (Z,0,31,True),(Z,0,32,True),(Z,0,33,False),(Z,30,31,True)]:
        ok,v,e=certificate(jump(B0,t),jump(row,t),d)
        assert ok==expected
        control.append([read(row)[3],t,d,v,e,ok])
    # In each positive case the returned bijection was checked on every edge.
    # Failure of a particular mapping alone does not rule out other maps.
    n=0;vertices=0;comp=0
    for N,q,D in [(26,(4,),()),(60,(1,2),(34,)),(120,(1,2,4),(44,44))]:
        a=np.array([start(N,q,D)],dtype='uint8')
        T=20+sum(d-10 for d in D)
        for t in range(T+3):
            if N==26 or t in (0,1,2,3,18,19,20,21,30,31,33,34,53,54,T-1,T,T+1,T+2):
                row=list(map(int,a[0]));g,_,_=make(row)
                w=decode(relabel(g,t+N+17))
                assert canon(row)==canon(w) and remaining(w)==max(0,T-t)
                for z in [0,1,19,20,43,10**12+1]:
                    assert canon(jump(row,z))==canon(jump(w,z));comp+=1
                n+=1;vertices+=len(g)
            a=step(a)
    return dict(graphs=n,vertices=vertices,forecasts=comp,certificate_fields=['q','time','radius','vertices','edges','map_valid'],balls=control)

if __name__=='__main__':
    result=dict(main=batch(),other=other(),graphs=graph_checks())
    path=Path(__file__).with_name('results.json')
    out=json.dumps(result,indent=2)+'\n'
    if sys.argv[1:]==['--create']:
        with path.open('x',encoding='utf8') as f:f.write(out)
    else:assert json.loads(path.read_text(encoding='utf8'))==json.loads(out)
    print('PASS',result['main']['direct_forecast_comparisons'],'forecasts,',result['other']['comparisons'],'suffix counts,',result['graphs']['graphs'],'graphs')
