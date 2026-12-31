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
doi='10.5281/zenodo.25603195'
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.142','Publication date: 2026-12-25','Resource type: Preprint',
    'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
_,title,abstract,keywords,refs=re.split(r'\n\n## [^\n]+\n\n',meta)
assert title.startswith('Generative Structural Theory v3.142 — ')
for s in ('pdftitle={'+title+'}', 'pdfsubject={DOI '+doi+'}', 'pdfkeywords={'+keywords+'}',
          'pdfauthor={Koji Okino}', '0009-0003-9273-9813', '25 December 2026',
          'PREPRINT', r'\bref{'+doi+'}'):
    assert s in en
assert doi in ja and '2026年12月25日' in ja and '確定版' in ja
assert en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip().replace('$','')==abstract
assert 'Fix the fifth form at zero.' in abstract and 'F_5=0' in en and 'F_5=0' in ja
assert refs==re.sub(r'^\[(\d)\]',r'\1.',ja.split('### 参考文献\n\n')[1].replace('\n\n','\n'),flags=re.M)
assert len(refs.splitlines())==4
for i,(r,(v,d)) in enumerate(zip(refs.splitlines(),
        [(137,25568004),(139,25583365),(140,25583375),(141,25603172)],strict=True),1):
    assert r.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — ')
    assert r.endswith(f'. SD Lab LLC. DOI 10.5281/zenodo.{d}')
    a,b=r.split('. ',1)[1].split(' DOI ')
    assert rf'[{i}]\enspace '+a.replace(' — ',' --- ')+r' \bref{'+b+'}' in en
    assert f'[{i},' in en or f'[{i}]' in en
print("Version, date, DOI, abstract, keywords and four numbered references agree.")
blocks=re.findall(r"\\\[\n(.*?)\n\\\]",en,re.S)
assert len(blocks)==56 and blocks==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
for i,s in enumerate(blocks,1):
    assert s.endswith(r'\tag{'+str(i)+'}')
assert len(re.findall(r'^\\sect(?:ion)?\{',en,re.M))==6
assert re.findall(r'^## (\d+)　',ja,re.M)==list('123456')
for a,b,k in [('Theorem','定理',5),('Corollary','系',1)]:
    assert re.findall(r'\\panel\{\\key\{'+a+r' (\d+)\.',en)==list('12345'[:k])
    assert re.findall(r'^\*\*'+b+r'(\d+)\*\*',ja,re.M)==list('12345'[:k])
assert sorted(x.name for x in ROOT.rglob('*.pdf'))==[PDF]
cmd='python -B code/replay.py --full'
assert [s for s in en.splitlines() if 'replay.py' in s] == [cmd]
for txt in (ja,read('README.md')):
    assert [s.strip() for s in txt.splitlines() if 'replay.py' in s] == [cmd]
assert '968' in abstract and '1906' in abstract and '524' in abstract and '18' in abstract
assert en.count(r'\panel{\key{Proposition.}')==ja.count('**命題**')==1
print("Six sections, five theorems, one proposition and one corollary.")
print("All 56 paired displays,",len(ja.splitlines()),"Japanese source lines and the replay command verified.")
assert sha256((ROOT/'data/F139.json').read_bytes()).hexdigest()=='1b17019c017c7e4a640ac3af0653867e949243ba864f24d885b9d576454bb41c'
assert sha256((ROOT/'data/profiles141.txt').read_bytes()).hexdigest()=='ddd21cd557fc1a17ca68112d910513f235fdd49b96a0515d029d34f2f5180d4b'
print("Coefficient and profile table digests verified.")

assert sha256((ROOT/'data/K142.json').read_bytes()).hexdigest()=='36a6ba378df6d60d5c38db50ebfd1ab15cb3aef22857b71dd40c22407fd4baac'
assert len((ROOT/'data/profiles142.txt').read_bytes())==968*16
assert sha256((ROOT/'data/profiles142.txt').read_bytes()).hexdigest()=='25da495fc084fe114c71aeb3eba94c5e81e349e84357bc1e28b11de87e433515'
assert 322**2+326**2==209960 and 209960-648==209312
assert 209312-4730-4075-2660-9055==188792
assert 372*(322+326)==241056
assert 2*212==424<322+372
for k in range(1,19):
    assert sum(range(2*k+1))-2*sum(range(k+1))==k*k
for txt in [en,ja]:
    assert r'\sum_u2k\le424<694' in txt
    assert r'\operatorname{ord}_v\Psi\ge\sum_u k(u,v)^2' in txt
    assert r'k\le11<18' in txt
assert 11**2<=127<12**2
assert 1787+min(188792-188673,241056-218246)==1906
print('Degrees, interpolation exponents and colengths for k from 1 through 18 verified.')
rows=read('results/common142.log').split('Jacobian rank\n')[1].splitlines()[:-1]
cert=[]
for row in rows:
    n,c,w,a,b=row.split()
    assert (a,b)==('54','3') and w in ('swapped','direct')
    cert.append((int(n),int(c),int(w=='swapped')))
table=[]
for line in blocks[48].splitlines():
    if re.match(r'^\s*\d+&',line):
        seq=tuple(map(int,line.strip(' \\').split('&')))
        assert len(seq)==6
        table.extend([seq[:3],seq[3:]])
assert sorted(cert)==sorted(table) and len(set(cert))==16
assert sum(n for n,_,_ in table)==1382 and 1906-1382==524==2*262
assert r'\deg\Psi_0\le1906-1382=524' in blocks[55]
for line in read('results/edges142.log').splitlines()[1:-1]:
    a,b,s,A,B,m,h,l,q,d,r=line.split()
    assert int(q)+int(r)-int(d)-99*int(A)*(a=='inf')-97*int(B)*(b=='inf')>=int(m)
print('Additional weighted orders, sixteen boundary rows and both final bounds verified.')
