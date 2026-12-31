"""Verify distribution integrity, representative examples and statements in both texts."""
from base import *
from readback import payload
from audit import audit
from spectrum import TABLE,WORDS,KEYS,lookup,read_pairs
from routes import cap,bg,split
from query import query
from export import universal
import csv,re,zlib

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
        for x in ['10.5281/zenodo.25149677','10.5281/zenodo.25149661','10.5281/zenodo.25125092','10.5281/zenodo.25125078']: assert x in t
    print('PASS',len(lines),'hashes, payload, log receipts, PDF and identifiers')

    cert=zlib.decompress((ROOT/'data/upper.zlib').read_bytes())
    assert len(cert)==8351101 and sha(cert)=='95b3f875932a8f9a6c3b4c1365df6975167c2b8505bd6a41827333c0502359d5'
    assert rb['version']=='v3.29' and info['date']=='2026-12-14'
    assert set(rb['logs_identical'])=={'origin','check','rebuild','nine_rows'}
    assert [info[k] for k in ('pages','theorems','lemmas','figures','references')]==[12,5,1,3,3]
    tex=(ROOT/'paper.tex').read_text()
    ja=(ROOT/'PROOF_ja.md').read_text()
    assert r'\text{minimum cost}-(\rho_h+41M_h(e))' in tex
    assert 'FINAL RELEASE' in tex and 'RESEARCH DRAFT' not in tex
    assert '41,730,048' in tex and '41,730,048' in ja
    for name in ('all_splits', 'v326', 'nine_rows'):
        receipt=load('results/'+name+'.json')
        output=(ROOT/'results'/(name+'.log')).read_bytes()
        assert receipt['exit']==0 and receipt['bytes']==len(output)
        assert receipt['sha256']==sha(output) and receipt['limit']==LIMIT
        assert receipt['peak_child_rss_bytes']<=LIMIT
    assert (ROOT/'results/nine_rows.log').read_text().endswith(
        'PASS 41730048 score comparisons; zero mismatches\n')
    release=load('results/release.json')
    assert release['nine_row_comparison']['historical_draft_execution_authenticated'] is False
    assert release['review_record']['sha256']=='6ed2f58359e8986de930c0fc24d9e50476d9aea82b1eaa083c009d1b77dc677d'
    for name,h in release['unchanged_draft_files'].items():
        assert sha((ROOT/name).read_bytes())==h
    def both(fields,ja_fields=None):
        assert '&'.join(map(str,fields)) in tex,fields
        if ja_fields is None:ja_fields=fields
        assert '| '+' | '.join(map(str,ja_fields))+' |' in ja,ja_fields
    def fmt(v):return f'{v:,}'
    def mono(s):return r'\texttt{'+s+'}'
    def commas(row):return ','.join(map(str,row))
    for group,strings in TABLE:
        row=[group]+strings.split()
        both(list(map(mono,row)),row)
    S=load('results/spectrum.json')
    assert S['lookup']==[list(r) for r in TABLE] and S['rows']==list(KEYS)
    assert S['extensions']==8707129344 and S['extensions']*512==prod(map(len,var.values()))
    assert (S['set_count'],S['joint_count'],S['membership_count'])==(78,97,139324)
    for g in range(40,44):
        r=S['systems'][str(g)]
        assert r['words']==sum(lookup(w)==g for w in WORDS)
        assert r['systems']==r['words']*S['extensions']
        row=[52-g,575-g,g,r['words']//2,fmt(r['systems'])]
        both(row)
        both([g]+[fmt(r[k]) for k in ('words','lists','minimum_size','maximum_size','union','intersection')])
    counter=[0,0]
    for line in tex.splitlines():
        m=re.match(r'^(\d+)&\\texttt\{(\d{6})\}&\\texttt\{(\d{6})\}&([\d&]+)\\',line)
        if not m:continue
        k,a,b,s=m.groups()
        assert [i for i,x,y in zip(KEYS,a,b) if x!=y]==[int(k)]
        x,_,X=query(a)
        y,_,Y=query(b)
        nums=list(map(int,s.split('&')))
        if len(nums)==2:
            assert nums==[x,y] and x!=y
            counter[0]+=1
        else:
            assert x==y and nums==[x,X.count(x),Y.count(y)] and nums[1]!=nums[2]
            counter[1]+=1
        both([k,mono(a),mono(b)]+nums,[k,a,b]+nums)
    assert counter==[5,6]
    for end in [497,489,479,443]:
        pairs0=universal(end)
        assert pairs0==[(p,q) for v,p,q in S['universal'] if v==end]
        both([end,', '.join(str(p) for p,q in pairs0),pairs0[0][1],len(pairs0)])
    with (ROOT/'results/upper.csv').open() as f:
        counts=[list(map(int,row)) for row in list(csv.reader(f))[1:]]
    assert [sum(r[i] for r in counts) for i in (4,5,6)]==[502631,105017,28963]
    for u,v,n,*vals in counts:
        k=vals[-1]
        if k:
            t=[fmt(n),fmt(n-k),fmt(k)]
            both([r'$571\to'+str(v)+'$']+t,['571→'+str(v)]+t)
            assert S['intervals'][str(v)]['sent']==k
    print('PASS lookup and count tables, eleven necessity examples and universal indices')
    w=load('results/cuts.json')
    assert sum(r['states'] for r in w['groups'].values())==2858616
    assert 2*sum(r['targets'] for r in w['groups'].values())==156
    assert w['partitions']=={str(a):list(v) for a,v in split.items()}
    assert w['bg']=={str(k):list(v) for k,v in bg.items()}
    assert cap=={int(k):n for k,n in load('results/model.json')['background']['III6'].items()}
    for en,jp,values in [('Position','位置',list(cap)),('Upper','始点',[a for a,b in bg.values()]),
                         ('Lower','終点',[b for a,b in bg.values()]),('Events','事象数',list(cap.values()))]:
        both([en]+values,[jp]+values)
    groups=['A' if k in split[20] else 'B' for k in cap]
    both(['Group']+['$'+x+'$' for x in groups],['群']+groups)
    cells=[commas(split[a]) for a in range(14,21)]
    both([r'\text{positions}']+cells,['Aの位置']+cells)
    assert sum(cap.values())==41
    for a,part in split.items():
        assert len(set(part))==len(part) and sum(cap[k] for k in part)==a
        if a>=21:assert set(part)==set(cap)-set(split[41-a])
    T=paths(571,497)
    for p in (2,139):assert commas(T[p]) in tex and commas(T[p]) in ja
    assert (T[138][-2],T[139][-2])==(514,530)
    with (ROOT/'results/candidates.csv').open() as f:
        rows0={tuple(map(int,r[:3])):r for r in list(csv.reader(f))[1:]}
    seq=rows0[497,2,139][-1].replace(' ',',')
    assert seq in tex and seq in ja
    for word,scores in [('000000',[39,41]),('000002',[42,42])]:
        g,P,z=query(word)
        assert [z[next(k for k,r in enumerate(P) if r[:3]==(497,2,q))] for q in (138,139)]==scores
    assert 'paths 2 and 138 give 39, while paths 2 and 139 give 41' in tex
    assert '経路2と138の最大差は39、経路2と139は41' in ja
    for path,vals in [('2,14,20,55,58,64,129,130,132,137,135,139',[11,5,3]),
                      ('2,5,6,0,10,68,69,73,138,139',[9,2,6])]:
        both(['$'+path+'$']+vals,[path]+vals)
    assert all(min(134+2*a,255-4*a)<175-a for a in range(42) if a<14 or a>26)
    assert 420+11+3*20+4*21==575 and 420+2*20+3*21==523
    assert (ROOT/'results/all_splits.log').read_text().endswith('PASS 33111 direct two-cut comparisons\n')
    print('PASS background capacities, thirteen partitions, example, comparison and boundary walks')
    audit()
if __name__=='__main__':records()
