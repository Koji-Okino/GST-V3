"""Match English and Japanese displays and compare tables to certificate logs."""
import limit
import re
from rebuild import ROOT,PDF
def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

en=read('paper.tex')
ja=read('PROOF_ja.md')
meta=read('ZENODO.md')
doi='10.5281/zenodo.25603243'
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.144','Publication date: 2026-12-25','Resource type: Preprint',
    'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
_,title,abstract,keywords,refs=re.split(r'\n\n## [^\n]+\n\n',meta)
assert title.startswith('Generative Structural Theory v3.144 — ')
for s in ('pdftitle={'+title+'}', 'pdfsubject={DOI '+doi+'}', 'pdfkeywords={'+keywords+'}',
          'pdfauthor={Koji Okino}', '0009-0003-9273-9813', '25 December 2026',
          'PREPRINT', r'\bref{'+doi+'}'):
    assert s in en
assert doi in ja and '2026年12月25日' in ja and '確定版' in ja
from hashlib import sha256
import json
assert en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()==abstract
assert refs.strip().replace('\n','\n\n') in ja
for i,(r,(v,d)) in enumerate(zip(refs.splitlines(),[(121,25507522),(139,25583365),
             (141,25603172),(142,25603195),(143,25603211)],strict=True),1):
    assert r.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — ')
    assert r.endswith(f'. SD Lab LLC. DOI 10.5281/zenodo.{d}')
    a,b=r.split('. ',1)[1].split(' DOI ')
    assert f'[{i}] '+a+r' \bref{'+b+'}' in en
    assert f'[{i},' in en or f'[{i}]' in en
print("Version, date, DOI, abstract, keywords and five references agree.")
blocks=re.findall(r"\\\[\n(.*?)\n\\\]",en,re.S)
assert len(blocks)==42 and blocks==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
for i,s in enumerate(blocks,1):
    assert s.endswith(r'\tag{'+str(i)+'}')
assert en.count(r'\sect{')==6 and en.count(r'\section{\textcolor{ink}{\sffamily The equality problem}}')==1
assert re.findall(r'\\key\{Theorem (\d)\.',en)==list('123')
assert re.findall(r'\\key\{Lemma (\d)\.',en)==list('12')
command='python -B code/replay.py --full'
assert all(x.splitlines().count(command)==1 for x in [en,ja,read('README.md')])
print("Seven sections, three theorems, two lemmas and 42 bilingual displays verified.")
assert sha256((ROOT/'data/profiles143.txt').read_bytes()).hexdigest()=='a45245ac774eba243d424b990b6ce3081685ce012f90563924be989529d6a2ed'
def table(number):
    return [r.split(r'\\')[0].strip().replace(' ','') for r in blocks[number-1].splitlines()[2:-1]]
rows=read('results/centers.log').splitlines()[1:10]
assert ['&'.join(a.split()+(['-'] if len(a.split())==4 else [])) for a in rows]==table(21)
curve=read('results/curve.log').splitlines()
assert len(curve)==13 and len(json.loads(read('data/residual.json'))['points'])==326
assert 'rows 326 rank 252 columns 253' in curve[0]
assert '420 420 399 398 399 gcd degree 57' in curve[3]
for e,f in zip(curve[4:],rows,strict=True):
    assert f.split()[:3]==e.split()[3:6]
assert '440 distinct new parameters' in read('results/slices.log') and '440 distinct new' in en
assert '613, 583' in read('results/low144.log') and '613,583' in en
pro=read('results/projection144.log').splitlines()
n={(int(i),int(j)):int(k) for i,j,k in map(str.split,pro[2:9])}
for i,row in enumerate(table(41),1):
    nums=[n.get((i,j),0) for j in range(3,6)]
    assert row=='&'.join(map(str,[i]+nums+[sum(nums)]))
assert sum(1 for r in pro if r.endswith(' 3322221'))==4
assert sum(1 for r in pro if r.endswith(' 33321111'))==2
newton=read('results/newton144.log').splitlines()
assert len(newton)==6
for row,bound,degree in zip(newton[3:5],(684,648),(613,583),strict=True):
    assert row==f'Degree bound {bound} samples {bound+1} extra check at {bound+7} resultant degree {degree}'
assert 'Primitive gcd degree 325' in newton[-1]
assert 'newton144.py' in en and 'newton144.py' in ja
print("Checked nine centers, both interpolations, elimination degrees and projection counts.")
