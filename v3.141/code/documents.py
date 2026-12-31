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
doi='10.5281/zenodo.25603172'
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.141','Publication date: 2026-12-25','Resource type: Preprint',
    'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
_,title,abstract,keywords,refs=re.split(r'\n\n## [^\n]+\n\n',meta)
assert title.startswith('Generative Structural Theory v3.141 — ')
for s in ('pdftitle={'+title+'}', 'pdfsubject={DOI '+doi+'}', 'pdfkeywords={'+keywords+'}',
          'pdfauthor={Koji Okino}', '0009-0003-9273-9813', '25 December 2026',
          'PREPRINT', r'\bref{'+doi+'}'):
    assert s in en
assert doi in ja and '2026年12月25日' in ja and '確定版' in ja
assert en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip().replace('$','')==abstract
assert refs==ja.split('## 参考文献\n\n')[1]
assert len(refs.splitlines())==4
for i,(r,(v,d)) in enumerate(zip(refs.splitlines(),
        [(119,25507250),(137,25568004),(139,25583365),(140,25583375)],strict=True),1):
    assert r.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — ')
    assert r.endswith(f'. SD Lab LLC. DOI 10.5281/zenodo.{d}')
    a,b=r.split('. ',1)[1].split(' DOI ')
    assert f'[{i}] '+a+r' \bref{'+b+'}' in en
    assert f'[{i},' in en or f'[{i}]' in en
print("Version, date, DOI, abstract, keywords and four numbered references agree.")
blocks=re.findall(r"\\\[\n(.*?)\n\\\]",en,re.S)
assert len(blocks)==59 and blocks==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
for i,s in enumerate(blocks,1):
    assert s.endswith(r'\tag{'+str(i)+'}')
assert len(re.findall(r'^\\sect(?:ion)?\{',en,re.M))==5
assert re.findall(r'^## (\d+)　',ja,re.M)==list('12345')
for a,b,k in [('Theorem','定理',4),('Corollary','系',1)]:
    assert re.findall(r'\\panel\{\\key\{'+a+r' (\d+)\.',en)==list('1234'[:k])
    assert re.findall(r'^\*\*'+b+r'(\d+)\*\*',ja,re.M)==list('1234'[:k])
assert sorted(x.name for x in ROOT.rglob('*.pdf'))==[PDF]
cmd='python -B code/replay.py --full'
assert [s for s in en.splitlines() if 'replay.py' in s] == [r'\verb|'+cmd+'|']
for txt in (ja,read('README.md')):
    assert [s.strip() for s in txt.splitlines() if 'replay.py' in s] == [cmd]
assert '978' in abstract and '188792' in abstract and '18' in abstract
print("Five sections, four theorems and one corollary.")
print("All 59 paired displays,",len(ja.splitlines()),"Japanese source lines and the replay command verified.")
assert sha256((ROOT/'data/F139.json').read_bytes()).hexdigest()=='1b17019c017c7e4a640ac3af0653867e949243ba864f24d885b9d576454bb41c'
assert sha256((ROOT/'data/profiles141.txt').read_bytes()).hexdigest()=='ddd21cd557fc1a17ca68112d910513f235fdd49b96a0515d029d34f2f5180d4b'
print("Coefficient and profile table digests verified.")

# The interpolation exponent in (56) is one more than the largest total
# degree outside the product. Check the inline math as well as the displays.
proof_en = en.split(r'\tag{58}',1)[1].split(r'\finish',1)[0]
proof_ja = ja.split(r'\tag{58}',1)[1].split('□',1)[0]
inline = [re.findall(r'\$([^$\n]+)\$', s) for s in (proof_en,proof_ja)]
assert sorted(inline[0]) == sorted(inline[1])  # word order differs
for formula in (r'M=N=(x,w)^k',r'MN=(x,w)^{2k}',r'h_i=\max(2k-i,0)',r'n_a=2k',
                r'\sum_a n_a=2\sum_u k(u,v)\le 2\cdot212=424<647',
                r'\binom{2k+1}{2}-2\binom{k+1}{2}=k^2'):
    assert inline[0].count(formula) == 1, formula
for k in range(1,19):
    # Multiply minimal generators and count standard monomials directly.
    generators = [(i,k-i) for i in range(k+1)]
    product = {(i+a,j+b) for i,j in generators for a,b in generators}
    assert product == {(i,2*k-i) for i in range(2*k+1)}
    heights = [min(j for a,j in product if a<=i) for i in range(2*k+1)]
    exponent = max(i+h for i,h in enumerate(heights) if h)
    assert exponent == 2*k and sum(heights)-2*sum(range(k+1)) == k*k
assert 2*212 == 424 < 647
print("Corollary 1 verified in both texts. For k=1..18, n_a=2k, contribution k^2, sum of exponents at most 424.")
for j,n,p in [(1,212,188792),(8,26,2948),(9,23,2330),(10,21,1886),(16,13,736),(17,12,652),(18,11,582)]:
    assert (212//j,2*(188792//(2*j*j)))==(n,p)
print("All seven threshold calculations verified.")
