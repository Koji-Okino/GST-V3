"""Check the payload, logs, linked examples and selected arithmetic."""
from base import *
from readback import payload
from audit import audit
from witness import cap, bg, split, lift, marks_for, placement, required
import zlib

from collections import deque
from sharp import build
from model import criterion,ends
from floors import floors

def cut_minima(T,G,p,j,h):
    """0-1 BFS. Forbid lengths below h, and remember whether h was visited."""
    start = (p,j,len(T[p])-1==h)
    dist = {start:0}
    queue = deque([start])
    while queue:
        x,k,hit = queue.popleft()
        d = dist[x,k,hit]
        for y,l,r,t,_ in G[x]:
            if len(T[y])-1<h or l<k<r:
                continue
            new = (y, k if k<=l else k+t-r, hit or len(T[y])-1==h)
            if d<dist.get(new,float('inf')):
                dist[new] = d
                queue.appendleft(new)
        for u in (k-1,k+1):
            if 0<=u<len(T[x]):
                new = (x,u,hit)
                if d+1<dist.get(new,float('inf')):
                    dist[new] = d+1
                    queue.append(new)
    return dist

def check_crossings():
    results=[]
    for v in ends:
        T,G,common=build(571,v,required)
        C=[[e for e in row if e[0] in common[x]] for x,row in enumerate(G)]
        X,Y=criterion(v)
        h=max(map(len,T))-2
        R=floors(T)[h]
        for p in X:
            i=next(j for j,z in enumerate(T[p]) if z in (499,491,481,445))
            A=cut_minima(T,G,p,1,h)
            B=cut_minima(T,G,p,i,h)
            A0=cut_minima(T,C,p,1,h)
            B0=cut_minima(T,C,p,i,h)
            for q in Y:
                assert A[q,4,True]==R[T[p][1]][T[q][4]]==2
                assert B[q,1,True]==R[T[p][i]][T[q][1]]==i-2
                assert A0[q,4,True]==2 and B0[q,1,True]==i+1
                results.append([v,p,q,h,i,A[q,4,True],B[q,1,True],A0[q,4,True],B0[q,1,True]])
    assert len(results)==60
    assert [497,2,138,5,5,2,3,2,6] in results
    print('PASS 60 pairs at H-1, union (2, i-2), common subgraph (2, i+1)')

def records():
    names={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file()}
    lines=(ROOT/'SHA256SUMS.txt').read_text().splitlines()
    members=[s.split('  ',1) for s in lines]
    assert len(lines)==len(names)-1 and {n for h,n in members}==names-{'SHA256SUMS.txt'}
    for h,n in members:assert sha((ROOT/n).read_bytes())==h
    rb=load('results/readback.json')
    assert rb['payload']==payload()
    for name,a in rb['logs_identical'].items():
        data=(ROOT/'results'/(name+'.log')).read_bytes()
        b=load('results/'+name+'.json')
        assert a['bytes']==len(data) and a['sha256']==b['sha256']==sha(data)
        assert a['exit']==b['exit']==0 and b['peak_child_rss_bytes']<=b['limit']==LIMIT
    info=load('results/pdf_check.json')
    f=(ROOT/info['filename']).read_bytes()
    assert sha(f)==info['sha256']==rb['standalone_pdf_sha256'] and len(f)==info['bytes']
    assert sha((ROOT/'paper.tex').read_bytes())==info['tex_sha256']
    for n in ['paper.tex','ZENODO.md','PROOF_ja.md']:
        t=(ROOT/n).read_text()
        for x in ['10.5281/zenodo.25149661','10.5281/zenodo.25125092','10.5281/zenodo.25125078']: assert x in t
    print('PASS',len(lines),'hashes, payload, log receipts, PDF and identifiers')

    cert=zlib.decompress((ROOT/'data/upper.zlib').read_bytes())
    assert len(cert)==10827231 and sha(cert)=='6a9199d0f216df9e4079bb6bff8857b3ebad602a3fe8d4cb3bad169be4184ab9'
    assert rb['version']=='v3.28' and info['date']=='2026-12-14'
    assert set(rb['logs_identical'])=={'origin','check','rebuild'}
    assert prod(len(x) for x in var.values())//16==278628139008
    assert len(var[626])==len(var[756])==4
    tex=(ROOT/'paper.tex').read_text()
    proof=(ROOT/'PROOF_ja.md').read_text()
    for k,d in required.items():
        for part in var[k][d]:
            a='('+','.join(map(str,part))+')'
            assert a in tex and a in proof
    w=load('results/witness.json')
    assert w['partitions']=={str(k):list(v) for k,v in split.items()}
    assert w['intervals']=={str(k):list(v) for k,v in bg.items()}
    assert cap=={int(k):n for k,n in load('results/model.json')['background']['III6'].items()}
    assert sum(cap.values())==41
    def listrow(data):
        return '&'.join(map(str,data))
    for k,vs in [('Position',cap),('Capacity',cap.values())]:
        assert k+'&'+listrow(vs)+'&' in tex
    row=next(s for s in tex.splitlines() if s.startswith(r'\text{positions}&'))
    entries=row.split('&')[1:]
    assert len(entries)==7
    assert '| Aの位置 | '+' | '.join(entries)+' |' in proof
    for a,s in enumerate(entries,14):
        subset=tuple(map(int,s.split(',')))
        assert subset==split[a] and len(set(subset))==len(subset)
        assert sum(cap[i] for i in subset)==a
        assert sum(n for i,n in cap.items() if i not in subset)==41-a
    assert set(split)==set(range(14,27))
    for a,S in split.items():assert sum(cap[i] for i in S)==a
    old=w['old_pair']
    for n in [3,4,9,12]:
        a=','.join(map(str,old['walks'][str(n)]))
        assert str(n)+'&$'+a+'$' in tex and '| '+str(n)+' | '+a+' |' in proof
    for h,ns,weights,b in [(3,'4, 12','1, 1',20),(4,'3, 4, 9','3, 3, 1',35),(5,'3','1',0)]:
        r,I,E,N=old['bounds'][str(h)]
        assert (I+41*E)//N==b
        assert listrow([h,r,ns,weights,I,E,N,b]) in tex
    for d,name in enumerate(['gap41','gap42']):
        ex=w['examples'][name]
        for h,r,b,c,walk in ex['rows']:
            m={3:4,4:2,5:3}[h]
            assert b==r+41*m and listrow([d,h,r,m,m,b,c]) in tex
    assert [(h,r,b,c) for h,r,b,c,_ in w['examples']['gap35']['rows']]==[(3,8,141,145),(4,4,107,142),(5,3,142,142)]
    x=next(x for x in w['walks'] if x[:3]==[497,2,138])
    assert ','.join(map(str,x[-1])) in tex
    for t in (2,138):assert ','.join(map(str,paths(571,497)[t])) in tex
    m=lift(placement(497,2,138,required,marks_for(5,20)),x[-1],True)
    assert len(m)==574 and sum(not isinstance(k,int) for k in m)==10
    for name,K,L,d in [('gap35',310,417,452),('gap41',420,509,550),('gap42',420,508,550),('gap43',420,531,574)]:
        r=w['examples'][name]
        assert (r['K'],r['L'],r['d'],r['gap'])==(K,L,d,d-L)
    print('PASS upper data, chosen rules, capacity table, 13 partitions, worked bounds and common route')
    check_crossings()
    audit()

if __name__=='__main__':records()
