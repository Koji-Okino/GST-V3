"""Check the payload, logs, linked examples and selected arithmetic."""
from base import *
from readback import payload
from query import solve
from detours import start,push
from itertools import combinations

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
        for x in ['10.5281/zenodo.25125092','10.5281/zenodo.25125078']: assert x in t
    print('PASS',len(lines),'hashes, payload, log receipts, PDF and identifiers')

    summary=load('results/summary.json')
    for key,want in [('fixed',(35548474008,6749793280,2706647040)),('free',(17147328770,15071587246,649485312))]:
        a=summary[key]['with_settings']
        assert want==(a['cases'],a['pair_only']+a['triple'],a['triple'])
    for v,x,y in [(530,5,6),(497,25,18),(489,51,18),(479,83,18),(443,121,18)]:
        T=paths(571,v)
        assert Counter(T[i][1] for i in summary['square_paths'][str(v)])=={557:x,570:y}
    T=paths(521,514)
    assert [T[i] for i in [0,1,2]]==[(521,515,514),(521,519,516,514),(521,519,518,514)]
    assert active(521,514)==[626] and len(var[626])==4
    for digit,walk in enumerate([[0,1],[0,2,1],[0,3,4,2,1],[0,4,2,1]]):
        E=edits(T,book({626:digit}))
        G=[[] for _ in T]
        for i,j in E:G[i].append(j)
        assert bfs(G,0)[1]==len(walk)-1
        assert E[0,walk[1]]==(0,2,3)
        A=start(2)
        for i,j in zip(walk,walk[1:]):A=push(A,E[i,j])
        assert all(A[i][j]==min(i+j,5-i-j) for i in range(3) for j in range(4))
    print('PASS weighted counts, first steps and row 626')
    ABC=[(0,4),(1,5),(3,2)]
    for h in [0,4]:
        z=solve(571,530,2,31,h,ABC)
        assert z['minima']==[3]*3 and z['minimal_failure']==ABC
        for pair in combinations(ABC,2):
            z=solve(571,530,2,31,h,pair)
            assert z['compatible'] and z['minima']==[3,3]
        z=solve(571,530,2,31,h,[(0,4),(1,2)])
        assert not z['compatible'] and z['minima']==[3,1]
        assert {tuple(w['costs']) for w in z['zero_digit_walks']}=={(3,3),(4,1)}
        if h==4:
            z=solve(571,530,2,31,h,ABC)
            assert [w['costs'] for w in z['zero_digit_walks']]==[[3,4,3],[4,3,3],[3,3,5]]
    print('PASS fixed and free triple, all six pair queries and both outside-pair tests')
    from routes import replay
    routes=load('results/routes.json')
    lines=(ROOT/'results/v326_distances.log').read_text().splitlines()
    assert len(lines)==len(routes)==23
    for key,line in zip(sorted(routes),lines):
        name,s=line.split(' ',1)
        assert name==key+'.json'
        r=routes[key]
        replay(r)
        m=json.loads(s)
        assert m['distance']==r['d'] and m['inversions']==r['K'] and m['retained']==[6]
        assert m['crossings']+m['retained_moves']+m['inversions']==r['d']
    assert sum(r['d'] for r in routes.values())==6252
    print('PASS 23 complete routes and 23 recorded v3.26 comparisons')

if __name__=='__main__':records()
