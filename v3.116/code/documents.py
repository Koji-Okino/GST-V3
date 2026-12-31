"""Check every displayed formula in both manuscripts, references and fixed metadata."""
import limit
from pathlib import Path
import re, hashlib
root=Path(__file__).resolve().parents[1]
e,j,z=[(root/name).read_text('utf-8') for name in ('paper.tex','PROOF_ja.md','ZENODO.md')]
en=re.findall(r'\\\[\s*(.*?)\s*\\\]',e,re.S)
ja=re.findall(r'\$\$\s*(.*?)\s*\$\$',j,re.S)
assert len(en)==63 and en==ja
for i,a in enumerate(en,1):assert a.endswith(r'\tag{'+str(i)+'}')
assert e.count(r'\sect{')==len(re.findall('^## [1-9]　',j,re.M))==8
assert e.count(r'\cont{')==18
assert 'DRAFT' not in e and 'PREPRINT' in e and '23 December 2026' in e
assert '\u78ba\u5b9a\u7248' in j and '2026\u5e7412\u670823\u65e5' in j
assert hashlib.sha256('\n'.join(en).encode()).hexdigest()=='7e0190b389475b8b6ec9eafcf215f0b8bc87afc36abab78b2c220f79374d9dba'
assert hashlib.sha256(z.encode()).hexdigest()=='a383b94cf1adeb6333fa4f37c7f16d3c63550072354e90ba285a8ebe184a10fa'
for src in (e,j):
    for term in (r'\mathcal P_F=\mathcal P_H=\mathcal P_J',r'\varnothing\ne\mathcal P_N=\mathcal P_O',
                 r'FHIJL&44/47',r'cuD=2f',r'3-2\cdot1=1',r'\boxed{16\,152}',r'72\,684'):
        assert term in src,term
head,title,description,keywords,refs=z.strip().split('\n\n## ')
assert head=="""Version: v3.116
Publication date: 2026-12-23
Resource type: Preprint
DOI: 10.5281/zenodo.25492388
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
def data(s,t):
    assert s.startswith(t+'\n\n')
    return s.split('\n\n',1)[1]
assert 'pdftitle={'+data(title,'Title')+'}' in e
assert data(title,'Title') in j
assert 'pdfkeywords={'+data(keywords,'Keywords')+'}' in e
assert '431 retained rays' in data(description,'Description') and '16,164' in description
assert '10.5281/zenodo.25492388' in j and e.count('10.5281/zenodo.25492388')==2
refs=data(refs,'References')
assert len(refs.splitlines())==2 and j.endswith(refs+'\n')
for ref in refs.splitlines():
    num,rest=ref.split('. ',1)
    t,d=rest.split('DOI ')
    assert '['+num+'] '+t+r'\bref{'+d+'}' in e

print('GST v3.116 final distribution. Eight sections and 63 consecutive numbered displays identical.')
print('Zenodo fields, title, keywords, description, DOI and two references checked.')
assert hashlib.sha256(e.encode()).hexdigest()=='120a71c4b8381de86203596fb04cb26770335e143c2136a30e026fdffd654650'
assert hashlib.sha256(j.encode()).hexdigest()=='e6fba95dc4a71ea865a1aee76d32430dd67fb8fc28e66ecfad845d3744f46bcb'
