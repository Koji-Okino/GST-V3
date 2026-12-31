"""Check bilingual equation bodies, metadata, citations, orders and document counts."""
from cubic137 import data,root
import re
def contents(name):
    return (root/name).read_text('utf8')
en,ja,meta=map(contents,['paper.tex','PROOF_ja.md','ZENODO.md'])
header,title,abstract,kw,refs=re.split(r'\n\n## [A-Za-z]+\n\n',meta)
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert header.splitlines()==['Version: v3.137','Publication date: 2026-12-25','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25568004','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert 'pdftitle={'+title+'}' in en and 'pdfkeywords={'+kw+'}' in en
a=en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert a.replace(r'\{','{').replace(r'\}','}').replace('$','')==abstract
assert '10.5281/zenodo.25568004' in ja and '2026年12月25日' in ja and ja.startswith('# GST v3.137　確定版　和文証明\n')
assert en.count(r'\sect{')==4 and en.count(r'\section{')==2
assert en.count(r'\key{Theorem ')==2 and en.count(r'\key{Corollary ')==1
assert len(re.findall(r'^## [1-5]　',ja,re.M))==5
eqs=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert len(eqs)==42 and eqs==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert all(s.endswith(r'\tag{'+str(i)+'}') for i,s in enumerate(eqs,1))
assert refs.strip()==ja.split('## 参考文献\n\n')[1].strip()
assert len(refs.splitlines())==6
for i,item in enumerate(refs.splitlines(),1):
    p,d=item.split('. SD Lab LLC. DOI ')
    assert p.startswith(f'{i}. Okino, K. (2026). ')
    assert p.split('(2026). ')[1] in en and r'\bref{'+d+'}' in en
for r,w,d,k,*_ in data('cubic137'):
    assert w in eqs[2] and w[k+1:]+w[:k].swapcase() in eqs[2]
assert 'AGkbMi' in eqs[2]
print('v3.137 preprint, DOI, date, metadata, abstract, six references and pole orders verified.')
print('Five sections, two theorems and one corollary. All 42 paired displays agree.')
print('Japanese lines',len(ja.splitlines()))
