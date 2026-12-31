"""Check recorded evidence and the files covered by the distribution manifest."""
from model import *
from query import solve, tables
from blocks import solve_blocks
from extremes import counts
import re
from readback import payload
def read(x):return (ROOT/x).read_bytes()
def txt(x):return read(x).decode('utf-8')
def report(x):return json.loads(read('results/'+x+'.json'))
def clean(x):return ''.join(x.split()).replace('{,}',',')
for name in ['proofs','replay','release_check']:
    r=report(name)
    assert r['exit']==0 and r['limit_bytes']==27_500_000_000
    assert 0<r['child_peak_rss_bytes']<r['limit_bytes'] and r['seconds']>0
    assert sha(read('results/'+name+'.log'))==r['log_sha256']
    assert not r['independent_scientific_verification']
readback=report('readback')
assert readback['version']=='v3.25' and readback['limit_bytes']==27_500_000_000
assert readback['payload']==payload() and readback['payload']['files']==38
assert not readback['independent_scientific_verification']
logs=readback['logs_identical']
assert set(logs)=={'release_check','proofs','replay'}
for name,entry in logs.items():
    raw=read('results/'+name+'.log')
    assert entry==dict(bytes=len(raw),sha256=sha(raw),exit=0)
log=txt('results/replay.log')
families=[list(map(int,x.split()[1:])) for x in log.splitlines() if x.startswith('all ')]
assert len(families)==12
assert {(z,b,c) for z,b,c,*_ in families}=={
    (z,b,c) for z in (0,1) for b,c in [(i,0) for i in range(5)]+[(2,1)]}
assert sum(x[-2] for x in families)==62838682 and sum(x[-1] for x in families)==100457060
assert len(families)*len(P)**2==1200 and sum(row[2] for row in families)*len(P)**2==200
assert len(paths(441,438))==2 and len(paths(273,36))==1
assert '2 × 6 × 100' in txt('README.md') and '重複度2' in txt('PROOF_ja.md')
print('PASS readback hashes, 1000 single-chain groups and 200 two-position groups with multiplicity two')
assert log.startswith(txt('results/proofs.log'))
rel=report('release')
assert rel['matching_inputs']==source['members'] and rel['sha256']==source['sha256']
assert rel['standalone_matches'] and rel['files']==338 and rel['manifest_matches']==337
f=report('pdf_check')
assert f['pages']==11 and f['figures']==3 and f['references']==3 and f['bookmarks']==10
assert f['text_match'] and f['rgb_144dpi_match'] and f['builds_compared']==2
assert f['filename']=='GST_v3.25_EN.pdf' and f['sha256']==readback['standalone_pdf_sha256']
assert f['tex_sha256']==sha(read('paper.tex')) and f['tex_overfull_or_underfull_warnings']==0
pdf=read(f['filename'])
assert sha(pdf)==f['sha256'] and len(pdf)==f['bytes']
assert list(ROOT.rglob('*.pdf'))==[ROOT/f['filename']]
tex=txt('paper.tex');ja=txt('PROOF_ja.md');meta=txt('ZENODO.md')
assert tex.count(r'\begin{tikzpicture}')==3 and tex.count(r'\sect{')==10
assert len(re.findall(r'^## [0-9]+　',ja,re.M))==10
def field(key):return meta.split('## '+key+'\n\n')[1].split('\n## ')[0].strip()
doi=field('DOI')
assert doi=='10.5281/zenodo.25125069'
assert all(doi in t for t in (tex,ja,txt('README.md'),txt('REVIEW.md')))
assert field('Title') in tex and field('Keywords') in tex
refs=field('References').splitlines()
assert len(refs)==3 and ja.strip().endswith(field('References'))
links=['https://orcid.org/0009-0003-9273-9813','https://doi.org/'+doi]
for i,s in enumerate(refs,1):
    label,title=s.split('. ',1);title,ref=title.split(' DOI ')
    assert int(label)==i and '['+label+'] '+title.replace('—','---')+r' \bref{'+ref+'}' in tex
    links.append('https://doi.org/'+ref)
assert links==f['links_checked_as_strings']
desc=field('Description').split('\n\n')
assert len(desc)==5 and [sha(' '.join(x.split()).encode()) for x in desc]==report('description')['paragraph_sha256']
assert all(f'{v:,}' in desc[-1] for v in (10160640,3628800,6531840))
assert all(v in log for v in ('PASS 1200 ordered projection groups','PASS 298 maximal cut sets','PASS interval comparability, 276','PASS packed pairs 768'))
for n in (298,18130,62838682,100457060,5823,5729,341088,1200,768,276,56,306607091538198528):
    assert str(n) in log and all(f'{n:,}' in clean(x) for x in (ja,tex)),n
def row(vals,jp,eng):
    assert '|'+ '|'.join(map(str,vals))+'|' in clean(jp), vals
    assert '&'+'&'.join(map(str,vals)) + r'\\' in clean(eng), vals
for a,b in [(0,6),(1,7)]:
    place=lambda k:'.'*k+'abcdefghi'+'.'*(7-k)
    ans=solve(1,0,0,place(a),place(b))
    row([ans[k] for k in ('swaps_only','N','B','short_visit','distance')],ja,tex)
for z in (0,1):
    row([len(tables()[z,p,p,1]['walk'])-1 for p in range(10)],ja,tex)
assert r'0&6\lem\le27&0,\7' in clean(tex) and r'1&7\lem\le27&0' in clean(tex)
assert '|0|6〜27|0または7|' in clean(ja) and '|1|7〜27|0|' in clean(ja)
data=load('extremes.json')
local=data['local_counts']
assert len(local)==10
for a,b in zip((2,3,7,9,12),(14,15,16,17,18)):
    cells=[]
    for i in (a,b):
        v=local[str(i)];ar=[i]+v+[0]*(4-len(v))
        assert '|'+ '|'.join(map(str,ar))+'|' in clean(ja)
        cells+=ar
    assert '&'.join(map(str,cells))+r'\\' in clean(tex)
for key in ('backgrounds','long_only','tie','short_only','ordered'):
    row([format(x['totals'][key],',') for x in data['digits']],ja,tex)
for z in (0,1):
    assert len(data['digits'][z]['by_height'])==28
nine=counts(1,0,0,[1]*9)
assert nine==dict(maximum=98,ordered=10160640,long_only=0,tie=6531840,short_only=3628800)
for k in ('ordered','tie','short_only'):
    assert all(format(nine[k],',') in clean(s) for s in (ja,tex,meta))
assert solve(1,0,0,'abcdefghi.......','.......abcdefghi')['distance']==62
assert solve(1,0,0,'abcdefghi.......','.......ihgfedcba')['distance']==98
assert solve_blocks(dict(blocks=[[571,530,1,1]],order=[0]))['local_costs']==[{5:0,4:2,3:4}]
print('PASS run records, release inputs, 11-page PDF digest, 3 figures, 3 references and 5 description paragraphs')
print('PASS bilingual rows, nine unit positions, direct and reversed orders, three-length local test')
lines=txt('SHA256SUMS.txt').splitlines()
exp={n:h for h,n in (l.split('  ',1) for l in lines)}
assert 'SHA256SUMS.txt' not in exp and len(exp)==len(lines)==39
assert set(exp)|{'SHA256SUMS.txt'}=={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file()}
assert all(sha(read(n))==x for n,x in exp.items())
print('PASS manifest entries',len(exp))
