"""Check every displayed formula in both manuscripts, references and fixed metadata."""
import limit
from pathlib import Path
import re, hashlib
root=Path(__file__).resolve().parents[1]
e,j,z=[(root/name).read_text('utf-8') for name in ('paper.tex','PROOF_ja.md','ZENODO.md')]
en=re.findall(r'\\\[\s*(.*?)\s*\\\]',e,re.S)
ja=re.findall(r'\$\$\s*(.*?)\s*\$\$',j,re.S)
assert len(en)==56 and en==ja
for i,a in enumerate(en,1):assert a.endswith(r'\tag{'+str(i)+'}')
assert e.count(r'\sect{')==len(re.findall('^## [1-9]　',j,re.M))==8
assert e.count(r'\cont{')==17
assert 'PREPRINT' in e and 'DRAFT' not in e.upper()
assert j.splitlines()[0].endswith('\u78ba\u5b9a\u7248')
assert hashlib.sha256('\n'.join(en).encode()).hexdigest()=='df5cafedd1f13bba1904301206095cc8aeca1bcef2dbf3a69ba635e0ec431aaf'
assert hashlib.sha256(z.encode()).hexdigest()=='2b5527aff70e747eed1a89556b412d4f2441f5d9ac41d57b4f670d6420636dbf'
for src in (e,j):
    for term in ('m=16.',r'\mathtt{112222212}',r'\mathtt{012222222}',
                 '834&336&75&18&18','38+50+4+2','12+6+40+0+1',
                 r'2L_I=L_N+L_Z',r'2L_H=L_L+L_Q',r'JT=ABKN+LOW',r'HT=INV-tABO',
                 r'9\,216Y^2(X-Y)',r'-82\,944',r'[-2:1]',r'$-63$',r'hi+uf=-u^2/2',r'\boxed{16\,164}',r'72\,738'):
        assert term in src,term
head,title,description,keywords,refs=z.strip().split('\n\n## ')
assert head=="""Version: v3.115
Publication date: 2026-12-22
Resource type: Preprint
DOI: 10.5281/zenodo.25476455
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
def data(s,t):
    assert s.startswith(t+'\n\n')
    return s.split('\n\n',1)[1]
assert 'pdftitle={'+data(title,'Title')+'}' in e
assert data(title,'Title') in j
assert 'pdfkeywords={'+data(keywords,'Keywords')+'}' in e
assert 'exactly sixteen split roots move' in data(description,'Description') and '16,164' in description
assert '10.5281/zenodo.25476455' in j and e.count('10.5281/zenodo.25476455')==2
refs=data(refs,'References')
assert len(refs.splitlines())==5 and j.endswith(refs+'\n')
for ref in refs.splitlines():
    num,rest=ref.split('. ',1)
    t,d=rest.split('DOI ')
    assert '['+num+'] '+t+r'\bref{'+d+'}' in e

print('Final preprint. Eight sections and 56 consecutive numbered displays identical.')
print('Zenodo fields, title, keywords, description, DOI and five references checked.')
