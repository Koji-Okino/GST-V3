"""Check the documentary record and all files after extraction."""
from base import *
from readback import payload
import re

def txt(n):
    return (ROOT/n).read_text(encoding='utf-8')
def result(n):
    return load('results/'+n+'.json')
tex=txt('paper.tex')
ja=txt('PROOF_ja.md')
meta=txt('ZENODO.md')
def field(n):
    return meta.split('## '+n+'\n\n')[1].split('\n## ')[0].strip()
pdf=result('pdf_check')
doi=field('DOI')
assert doi=='10.5281/zenodo.25125078'
assert pdf['filename']=='GST_v3.26_EN.pdf'
assert 'PREPRINT' in tex and 'RESEARCH DRAFT' not in tex
assert 'research_draft' not in txt('README.md') and 'research_draft' not in txt('code/readback.py')
assert all(doi in t for t in (ja,tex,txt('README.md'),txt('REVIEW.md')))
assert field('Title') in tex and field('Keywords') in tex and field('Version')=='v3.26'
assert field('Creator').splitlines()[1].strip()=='SD Lab LLC'
assert tex.count(r'\sect{')==len(re.findall(r'^## \d+　',ja,re.M))==10
assert tex.count(r'\begin{tikzpicture}')==pdf['figures']==3
assert pdf['pages']==pdf['visual_pages_checked']==11 and pdf['bookmarks']==10
assert pdf['text_match'] and pdf['rgb_144dpi_match'] and pdf['builds_compared']==2
assert pdf['tex_sha256']==sha((ROOT/'paper.tex').read_bytes())
assert list(ROOT.rglob('*.pdf'))==[ROOT/pdf['filename']]
data=(ROOT/pdf['filename']).read_bytes()
assert pdf['sha256']==sha(data) and pdf['bytes']==len(data)
refs=field('References').splitlines()
assert len(refs)==pdf['references']==3 and ja.strip().endswith(field('References'))
links=['https://orcid.org/0009-0003-9273-9813','https://doi.org/'+doi]
for i,s in enumerate(refs,1):
    num,ref=s.split('. ',1)
    title,key=ref.split(' DOI ')
    assert int(num)==i and '['+num+'] '+title.replace('—','---')+r' \bref{'+key+'}' in tex
    links.append('https://doi.org/'+key)
assert links==pdf['links_checked_as_strings']
desc=field('Description').split('\n\n')
assert len(desc)==5 and [sha(' '.join(x.split()).encode()) for x in desc]==result('description')['paragraph_sha256']
print('PASS PDF and source hashes, 11 pages, 3 figures, 3 references and 5 description paragraphs')
for n in [5729,5625,119278,37909,82188,3673728,1114,64300,1520,1440,55580,6350400,1278598750,29048]:
    assert all(f'{n:,}' in t for t in (ja,tex)),n
for n in [5729,5625,82188,3673728,64300,1520]:
    assert f'{n:,}' in meta
assert result('classification')['counts']=={'D':5625,'E':15,'N':89}
assert len(result('trees'))==72 and len(result('gaps'))==1520
routes=result('routes')
assert len(routes)==1520 and sum(n for K,n,route in routes)==29048
assert all(n==len(route)==K+row[-1]==K+row[-2]+1
           for row,(K,n,route) in zip(result('gaps'),routes))
assert all(w in ja and w in tex for w in ('2763666','6662673'))
print('PASS 1520 full-history route lengths and costs including inversions')
b=result('boundary')
assert sum(x['classes'] for x in b if x['height']==4)==64300
assert sum(len(x['failures']) for x in b)==1520
assert sum(x['classes'] for x in b if x['height']==3)==1114
assert 'abcabbacb' in ja and 'bcabcba' in ja and 'abcabbacb' in tex and 'bcabcba' in tex
print('PASS bilingual figures and counts, witnesses and example words')
readback=result('readback')
assert readback['version']=='v3.26' and readback['payload']==payload()
assert readback['standalone_pdf_sha256']==pdf['sha256']
assert readback['limit_bytes']==LIMIT and not readback['independent_scientific_verification']
for name in ('proofs','full','sources'):
    r=result(name)
    b=(ROOT/'results'/(name+'.log')).read_bytes()
    assert r['exit']==0 and r['limit_bytes']==LIMIT and 0<r['child_peak_rss_bytes']<LIMIT
    assert r['seconds']>0 and not r['independent_scientific_verification']
    assert r['log_sha256']==sha(b)
    assert readback['logs_identical'][name]==dict(bytes=len(b),sha256=sha(b),exit=0)
assert txt('results/full.log').startswith(txt('results/proofs.log'))
lines=txt('SHA256SUMS.txt').splitlines()
m={n:h for h,n in (row.split('  ',1) for row in lines)}
assert len(m)==len(lines)==readback['payload']['files']+1
assert set(m)|{'SHA256SUMS.txt'}=={x.relative_to(ROOT).as_posix() for x in ROOT.rglob('*') if x.is_file()}
assert all(sha((ROOT/n).read_bytes())==h for n,h in m.items())
print('PASS three log digests and manifest entries',len(m))
