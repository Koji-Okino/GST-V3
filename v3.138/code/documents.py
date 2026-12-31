"""Check the two sets of displays, references, metadata and certificate counts."""
import limit
from pathlib import Path
import re
from real138 import records,orbits
root=Path(__file__).resolve().parents[1]
def contents(name):
    return (root/name).read_text('utf8')
en,ja,meta=map(contents,['paper.tex','PROOF_ja.md','ZENODO.md'])
header,title,abstract,kw,refs=re.split(r'\n\n## [A-Za-z]+\n\n',meta)
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert header.splitlines()==['Version: v3.138','Publication date: 2026-12-25','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25583349','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert 'pdftitle={'+title+'}' in en and 'pdfkeywords={'+kw+'}' in en
a=en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert a.replace('$','')==abstract
assert '10.5281/zenodo.25583349' in ja and '2026年12月25日' in ja and ja.startswith('# GST v3.138')
assert '確定版' in ja and 'PREPRINT' in en
command='python -B code/replay.py --full'
assert all(command in text for text in (en,ja,contents('README.md')))
assert en.count(r'\sect{')==4 and en.count(r'\section{')==2
for label,count in [('Theorem',4),('Proposition',1),('Corollary',2)]:
    assert en.count(r'\key{'+label+' ')==count
assert len(re.findall(r'^## [1-5]　',ja,re.M))==5
eqs=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert len(eqs)==52 and eqs==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert all(s.endswith(r'\tag{'+str(i)+'}') for i,s in enumerate(eqs,1))
assert refs.strip()==ja.split('## 参考文献\n\n')[1].strip()
assert len(refs.splitlines())==4
for i,item in enumerate(refs.splitlines(),1):
    p,d=item.split('. SD Lab LLC. DOI ')
    assert p.startswith(f'{i}. Okino, K. (2026). ')
    assert p.split('(2026). ')[1] in en and r'\bref{'+d+'}' in en
    assert d=='10.5281/zenodo.'+['25507250','25560048','25567964','25568004'][i-1]
for row,rec in zip(contents('results/real138.log').splitlines()[2:14],records(),strict=True):
    k,w,slot,pole,chart,*sizes=row.split()
    assert rec[:3]==[int(k),w,int(slot)] and pole==w[int(slot)].upper()
    assert sum(map(int,sizes[2:5]))==len(rec[-1])
    assert k+r'&\mathtt{'+w+'}&'+pole+'&'+'&'.join(sizes[:-1])+r'\\' in eqs[8]
for i in (1,2):
    assert all(w in en and w in ja for w in orbits()[i][1])
print('v3.138 preprint, DOI, date, abstract, metadata and four references verified.')
print('Five sections, four theorems, one proposition and two corollaries.')
print('All 52 paired displays, twelve cubic table rows and both intermediate orbits agree.')
print('Japanese lines',len(ja.splitlines()))
