"""Compare both proofs, the fixed metadata and selected numerical statements."""
import limit
from pathlib import Path
import re

root=Path(__file__).resolve().parents[1]
def read(path):
    return (root/path).read_text(encoding='utf-8')
meta=read('ZENODO.md')
en=read('paper.tex')
ja=read('PROOF_ja.md')
assert meta.startswith("""Version: v3.153
Publication date: 2026-12-27
Resource type: Preprint
DOI: 10.5281/zenodo.25626538
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813

## Title

""")
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
_,title,desc,kws,refs=re.split('\n\n## [^\n]+\n\n',meta)
assert title.startswith("Generative Structural Theory v3.153 — ") and "pdftitle={"+title+"}" in en
assert 'pdfkeywords={'+kws+'}' in en and len(kws.split(', '))==8
assert title in ja and desc in en and len(desc.split('\n\n'))==3
assert '27 December 2026' in en and '2026年12月27日' in ja
assert 'pdfauthor={Koji Okino}' in en and 'DOI 10.5281/zenodo.25626538' in ja
assert 'pdfsubject={DOI 10.5281/zenodo.25626538}' in en
for t in (en,ja):
    assert 'SD Lab LLC' in t and '0009-0003-9273-9813' in t
    assert t.count('python -B code/replay.py --full')==1
nums=[25583375,25603211,25626456,25626492,25626511,25603172]
assert len(refs.splitlines())==6
for i,(ref,v,x) in enumerate(zip(refs.splitlines(),[140,143,148,151,152,141],nums,strict=True),1):
    assert ref.startswith(f"{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — ")
    body,doi=ref.split('DOI ')
    assert doi==f"10.5281/zenodo.{x}" and ref in ja
    assert f"[{i}] "+body[3:]+r"\bref{"+doi+"}" in en
print('Fixed metadata, abstract, author, date, DOI, ORCID, keywords and six references match.')
displays=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert len(displays)==48 and displays==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert all(x.endswith(r'\tag{'+str(i)+'}') for i,x in enumerate(displays,1))
assert en.count(r'\sect{')==6 and en.count(r'\cont{')==12
for i in range(1,6):
    assert en.count(r'\panel{\key{Theorem '+str(i)+'.}')==1 and ja.count(f'**定理{i}．**')==1
assert en.count(r'\key{Corollary.}')==ja.count('**系．**')==1
assert en.count(r'\key{Proof.}')==ja.count('**証明．**')==5
for x in [r'F_1&=-4(u+v)(u+3v)(2u-5v)CE',r'D=UVST',r'807,979,668,148,894,744,267,195,973',
          r'210001211333010',r'211001111003133',r'17r^3-3r^2+3r-1',r'000002222222220',
          '54514&43788',r'\deg R_{152}=19835',r'\deg S_{152}=17852','4125+1298=5423',
          r'u^2+u^{-2}\ne v^2+v^{-2}',r'uv=-1',r'uv=1',r'u^2=v^2']:
    assert x in en and x in ja,x
print('Five theorems, one corollary, 48 bilingual displays and selected inline data agree.')
for path,n in [('profiles143',964),('allocations152',62232),('pencils152',32),('minimum153',29)]:
    assert len(read('data/'+path+'.txt').splitlines())==n
print('Data file lengths 964, 62232, 32, 29 verified.')

assert desc in read("README.md")
assert 'PREPRINT' in en and ja.splitlines()[2].startswith('確定版')
for i,lo,hi,first,last in [(1,1,7,2,3),(2,8,11,4,5),(3,12,30,6,11),
                           (4,31,36,12,13),(5,37,48,14,18)]:
    assert f"&({lo})--({hi})&{first}--{last}" in en
    assert re.search(rf"^\| {i} \| [^|\n]+ \| \({lo}\)～\({hi}\) \| {first}～{last} \|$",ja,re.M)
for token in [r"27-26=1",r"\gcd(K,L)=1",r"t-8\mid C_1",r"N\mid C_2",r"t+8\mid C_3",
              "957",r"9,\ldots,19989",r"9,\ldots,17995","19990","19991","(6,4)","(3,2)","(3,3)"]:
    assert token in en and token in ja, token
print("English and Japanese guides, additional order checks and interpolation ranges agree.")
