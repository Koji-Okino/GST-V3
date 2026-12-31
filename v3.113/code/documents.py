"""Check every displayed formula in both manuscripts, references and fixed metadata."""
import limit
from pathlib import Path
import re, hashlib
root=Path(__file__).resolve().parents[1]
e,j,z=[(root/name).read_text('utf-8') for name in ('paper.tex','PROOF_ja.md','ZENODO.md')]
en=re.findall(r'\\\[\s*(.*?)\s*\\\]',e,re.S)
ja=re.findall(r'\$\$\s*(.*?)\s*\$\$',j,re.S)
assert len(en)==77 and en==ja
for i,a in enumerate(en,1):assert a.endswith(r'\tag{'+str(i)+'}')
assert e.count(r'\sect{')==len(re.findall('^## [1-9]　',j,re.M))==9
assert e.count(r'\cont{')==22
assert 'PREPRINT' in e and 'DRAFT' not in e.upper()
assert j.splitlines()[0].endswith('\u78ba\u5b9a\u7248') and '\u521d\u7a3f' not in j
# The displays and the metadata are frozen at the version examined in record 128.
assert hashlib.sha256(('\n'.join(en)).encode()).hexdigest()=='170659f4b1383313300f156e3aa2eeaa2d3a1d5229505348c3081f392bab51d5'
assert hashlib.sha256(z.encode()).hexdigest()=='d70463176ef445ead0d5d154e0159701171dc5a5a7052421ff15744e518ea04a'
assert all(s in e and s in j for s in (r'\lambda,\ell,d,Q', '(642551,-157102)/1116830', 'supplement.py'))
head,title,description,keywords,refs=z.strip().split('\n\n## ')
assert head=="""Version: v3.113
Publication date: 2026-12-22
Resource type: Preprint
DOI: 10.5281/zenodo.25476422
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
def data(s,t):
    assert s.startswith(t+'\n\n')
    return s.split('\n\n',1)[1]
assert 'pdftitle={'+data(title,'Title')+'}' in e
assert data(title,'Title') in j
assert 'pdfkeywords={'+data(keywords,'Keywords')+'}' in e
assert 'at least fifteen' in data(description,'Description') and '16,308' in description
assert '10.5281/zenodo.25476422' in j and e.count('10.5281/zenodo.25476422')==2
refs=data(refs,'References')
assert len(refs.splitlines())==4 and j.endswith(refs+'\n')
for ref in refs.splitlines():
    num,rest=ref.split('. ',1)
    t,d=rest.split('DOI ')
    assert '['+num+'] '+t+r'\bref{'+d+'}' in e
print('9 sections; all 77 numbered displays identical. No other displayed formulas.')
print('Final preprint, fixed Zenodo fields, version, title, keywords, DOI and 4 references verified.')
