"""Check bilingual displays, bibliographic details and reproduction instructions."""
import limit
from pathlib import Path
import re
from hashlib import sha256
from rebuild import ROOT, PDF

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

en=read('paper.tex')
ja=read('PROOF_ja.md')
meta=read('ZENODO.md')
doi='10.5281/zenodo.25583375'
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.140','Publication date: 2026-12-25','Resource type: Preprint',
    'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
_,title,abstract,keywords,refs=re.split(r'\n\n## [^\n]+\n\n',meta)
assert title.startswith('Generative Structural Theory v3.140 — ')
for s in ('pdftitle={'+title+'}', 'pdfsubject={DOI '+doi+'}', 'pdfkeywords={'+keywords+'}',
          'pdfauthor={Koji Okino}', '0009-0003-9273-9813', '25 December 2026',
          'PREPRINT', r'\bref{'+doi+'}'):
    assert s in en
assert doi in ja and '2026年12月25日' in ja and '確定版' in ja
assert en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip().replace('$','')==abstract
assert refs==ja.split('## 参考文献\n\n')[1]
assert len(refs.splitlines())==5
for i,(r,(v,d)) in enumerate(zip(refs.splitlines(),
        [(119,25507250),(129,25560048),(137,25568004),(138,25583349),(139,25583365)],strict=True),1):
    assert r.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — ')
    assert r.endswith(f'. SD Lab LLC. DOI 10.5281/zenodo.{d}')
    a,b=r.split('. ',1)[1].split(' DOI ')
    assert f'[{i}] '+a+r' \bref{'+b+'}' in en
    assert f'[{i},' in en or f'[{i}]' in en
print("Version, date, DOI, abstract, keywords and five numbered references agree.")
blocks=re.findall(r"\\\[\n(.*?)\n\\\]",en,re.S)
assert len(blocks)==57 and blocks==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
for i,s in enumerate(blocks,1):
    assert s.endswith(r'\tag{'+str(i)+'}')
assert len(re.findall(r'^\\sect(?:ion)?\{',en,re.M))==5
assert re.findall(r'^## (\d+)　',ja,re.M)==list('12345')
for a,b,k in [('Theorem','定理',4),('Corollary','系',2)]:
    assert re.findall(r'\\panel\{\\key\{'+a+r' (\d+)\.',en)==list('1234'[:k])
    assert re.findall(r'^\*\*'+b+r'(\d+)\*\*',ja,re.M)==list('1234'[:k])
assert sorted(x.name for x in ROOT.rglob('*.pdf'))==[PDF]
cmd='python -B code/replay.py --full'
assert [s for s in en.splitlines() if 'replay.py' in s] == [r'\verb|'+cmd+'|']
for txt in (ja,read('README.md')):
    assert [s.strip() for s in txt.splitlines() if 'replay.py' in s] == [cmd]
assert 'xy' in abstract and '190790' in abstract and '18' in abstract
print("Five sections, four theorems and two corollaries.")
print("All 57 paired displays,",len(ja.splitlines()),"Japanese source lines and the replay command verified.")
assert sha256((ROOT/'data/F139.json').read_bytes()).hexdigest()=='1b17019c017c7e4a640ac3af0653867e949243ba864f24d885b9d576454bb41c'
assert sha256((ROOT/'data/quartic140.json').read_bytes()).hexdigest()=='483443aac91111d2be16aa345c9624b9528e18662d0ae4cb23d425dcb59684b0'
print("Exact certificate and coefficient table digests verified.")
