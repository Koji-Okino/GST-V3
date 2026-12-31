"""Compare bibliographic entries, abstracts and all numbered displays."""
import limit
from pathlib import Path
from hashlib import sha256
import re
root=Path(__file__).resolve().parents[1]
src,ja,meta=[(root/k).read_text('utf-8') for k in ('paper.tex','PROOF_ja.md','ZENODO.md')]
assert re.findall(r'^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
block,title,desc,keys,refs=re.split(r'\n\n## [^\n]+\n\n',meta.strip())
assert block.splitlines()==['Version: v3.148','Publication date: 2026-12-26','Resource type: Preprint',
  'DOI: 10.5281/zenodo.25626456','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert title.startswith('Generative Structural Theory v3.148 — ')
for t in ['pdftitle={'+title+'}', 'pdfkeywords={'+keys+'}', 'pdfsubject={DOI 10.5281/zenodo.25626456}',
          'pdfauthor={Koji Okino}', '26 December 2026','PREPRINT',desc]:
    assert t in src,t
assert title in ja and '2026年12月26日' in ja and '確定版' in ja
assert src.count(r'\sect{')==3 and len(re.findall(r'^## [1-4]．',ja,re.M))==4
assert re.findall(r'\\key\{Theorem (\d+)\.\}',src)==['1','2','3']
assert re.findall(r'\*\*定理(\d+)．\*\*',ja)==['1','2','3']
for t in ['0009-0003-9273-9813','SD Lab LLC','10.5281/zenodo.25626456','10,691','10,940','249','7/4','768','184']:
    assert all(t in text for text in (src,ja)),t
assert '残る249射影' in ja.strip().splitlines()[-1] and '249 open projections' in src.split(r'\subhead{Open questions}')[-1]
refs=refs.splitlines()
assert len(refs)==5
for i,(line,v) in enumerate(zip(refs,[121,143,145,146,147]),1):
    assert line in ja
    assert line.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — ')
    work,doi=line.split(' DOI ')
    assert re.fullmatch(r'10\.5281/zenodo\.\d{8}',doi)
    assert f'[{i}] '+work.split('. ',1)[1]+r' \bref{'+doi+'}' in src
    assert f'[{i},' in src or f'[{i}]' in src.split(r'\sect{References')[0]
print('Metadata, abstract, five references, four sections and three theorems verified.')
eq=re.findall(r'\\\[\n(.*?)\n\\\]',src,re.S)
assert eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert len(eq)==src.count(r'\tag{')==ja.count(r'\tag{')==39
for i,s in enumerate(eq,1):
    assert s.endswith(r'\tag{'+str(i)+'}')
print('All 39 numbered displays agree in order and content.')
print('Display digest',sha256('\n\n'.join(eq).encode()).hexdigest())
cmd='python -B code/replay.py --full'
assert src.count(cmd)==1 and ja.count(cmd)==1
assert cmd in src.splitlines() and '    '+cmd in ja.splitlines()
assert sha256((root/'data/profiles143.txt').read_bytes()).hexdigest()=='a45245ac774eba243d424b990b6ce3081685ce012f90563924be989529d6a2ed'
assert len(set((root/'data/profiles143.txt').read_text().splitlines()))==964
print('Verified 964 inherited profiles and full replay command.')
