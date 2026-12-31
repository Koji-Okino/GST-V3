"""Check every displayed formula in both manuscripts, references and fixed metadata."""
import limit
from pathlib import Path
import re, hashlib
root=Path(__file__).resolve().parents[1]
e,j,z=[(root/name).read_text('utf-8') for name in ('paper.tex','PROOF_ja.md','ZENODO.md')]
en=re.findall(r'\\\[\s*(.*?)\s*\\\]',e,re.S)
ja=re.findall(r'\$\$\s*(.*?)\s*\$\$',j,re.S)
assert len(en)==59 and en==ja
for i,a in enumerate(en,1):assert a.endswith(r'\tag{'+str(i)+'}')
assert e.count(r'\sect{')==len(re.findall('^## [1-9]　',j,re.M))==8
assert e.count(r'\cont{')==19
assert 'PREPRINT' in e and 'DRAFT' not in e.upper()
assert j.splitlines()[0].endswith('\u78ba\u5b9a\u7248') and '\u521d\u7a3f' not in j
assert hashlib.sha256('\n'.join(en).encode()).hexdigest()=='8f7677359c2b7ad5886065347479a202be12721e05ddebfe64b9c69ca32ab0d8'
assert hashlib.sha256(z.encode()).hexdigest()=='058e16cf7a73a931196c48a7defa0276cc2845d4c0d5069254d504b0e23ef91f'
for src in (e,j):
    for fragment in (r'm_I=m_L=2', r'\mathcal N(36)\cap\mathcal N(j)=E\cup\{36\}',
                     r'\{36,47,49,50\}', r'x_P\le2d<3d', r'BFHIJLNOQPWV',
                     'FHJQP','FHJNO',r'-(i+1)/a=0','40R','L(0)=0'):
        assert fragment in src,fragment
    assert r'E\cup\{18,36\}' not in src
assert en[42]==r'x_A=x_L=2d,\quad x_J=x_F=d,\quad x_O=0,\quad x_P\ge3d .\tag{43}'
head,title,description,keywords,refs=z.strip().split('\n\n## ')
assert head=="""Version: v3.114
Publication date: 2026-12-22
Resource type: Preprint
DOI: 10.5281/zenodo.25476445
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
def data(s,t):
    assert s.startswith(t+'\n\n')
    return s.split('\n\n',1)[1]
assert 'pdftitle={'+data(title,'Title')+'}' in e
assert data(title,'Title') in j
assert 'pdfkeywords={'+data(keywords,'Keywords')+'}' in e
assert 'all four roots' in data(description,'Description') and '16,200' in description and '104 candidate pairs' in description
assert '10.5281/zenodo.25476445' in j and e.count('10.5281/zenodo.25476445')==2
refs=data(refs,'References')
assert len(refs.splitlines())==4 and j.endswith(refs+'\n')
for ref in refs.splitlines():
    num,rest=ref.split('. ',1)
    t,d=rest.split('DOI ')
    assert '['+num+'] '+t+r'\bref{'+d+'}' in e
print('Corrected common neighborhoods, (43), reflected case and ray labels verified.')
print('8 sections, all 59 numbered displays identical. No other displayed formulas.')
print('Final preprint, fixed Zenodo fields, version, title, keywords, DOI and 4 references verified.')
