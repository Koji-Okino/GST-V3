"""Bilingual displays, word lists, counts and Zenodo record."""
import limit
from pathlib import Path
import re, json, hashlib
from cubic135 import reflect
root = Path(__file__).resolve().parents[1]
def txt(name): return (root/name).read_text('utf-8')
def data(name): return json.loads(txt('data/'+name+'.json'))
en,ja,meta = map(txt,('paper.tex','PROOF_ja.md','ZENODO.md'))
eq = re.findall(r"\\\[\n(.*?)\n\\\]",en,re.S)
assert len(eq)==50 and eq==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert all(x.endswith(r'\tag{'+str(i)+'}') for i,x in enumerate(eq,1))
assert hashlib.sha256('\n\n'.join(eq).encode('utf8')).hexdigest() == 'ebb3e3c6cfc1cf181b5d1cc4466f28bb103883edacb54ac89fd75913592bd0b5'
assert 'PREPRINT' in en and '確定版' in ja
assert '0009-0003-9273-9813' in ja and 'SD Lab LLC' in ja
assert '研究初稿' not in ja and 'DRAFT' not in en
parts=en.split(r'\begin{document}')[-1]
assert parts.count(r'\sect{')+parts.count(r'\section{')==6
assert len(re.findall(r'^## \d　',ja,re.M)) == 6
assert re.findall(r'\\panel\{\\key\{(Theorem \d|Proposition \d)\.',en)==[
    'Theorem 1','Proposition 1','Theorem 2','Theorem 3']
print('Six sections, three theorems and one proposition. All 50 numbered displays agree.')
print('PROOF_ja.md lines',len(ja.splitlines()))
prev,cert,last,orders = map(data,('orders135','square136','simple136','orders136'))
assert len(prev)==24 and len(orders)==12
assert sorted([x[:3] for x in cert]+[last[:3]]+orders)==sorted(prev)
assert last[:4]==[5,'AlGkImBi','L',2]
log = txt('results/square136.log').splitlines()[1:12]
assert [x.split() for x in log] == [list(a) for a in re.findall(
    r'(\d+)&\\mathtt\{(\w+)\}&(\w)&(\d+)&(\d+)&(\d+)',eq[3])]
assert [a[1] for a in cert]==[x.split()[1] for x in log]
assert len(last[4])==819 and sum(len(a[4]) for a in cert)+len(last[4])==5992
assert 11*476+819==6055
words = sorted(x[1] for x in orders)
for text,stop in [(en,r'\sect{'),(ja,'## 2　')]:
    s = text.split(r'\begin{document}')[-1].split(stop)[0]
    assert 'AlGkImBi' in s and 'kImBiaL' in s
    w = re.findall(r'\\mathtt\{([A-Za-z]{6})\}',s)
    assert sorted(w)==words and all(reflect(x)==y and reflect(y)==x for x,y in zip(w[::2],w[1::2]))
    assert '5,992' in s and '6,055' in s
print('Twelve exclusions, 5992 nonzero weights and six surviving reflection pairs agree.')
doi='10.5281/zenodo.25567964'
top,title,desc,kw,refs = re.split(r'\n\n## [^\n]+\n\n',meta.strip())
assert top.splitlines()==['Version: v3.136','Publication date: 2026-12-25',
    'Resource type: Preprint','DOI: '+doi,'Creator: Okino, Koji',
    'Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall('^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert 'pdftitle={'+title+'}' in en and 'pdfkeywords={'+kw+'}' in en
assert desc==en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert title in ja and doi in ja and '2026年12月25日' in ja and '25 December 2026' in en
assert refs in ja and len(refs.splitlines())==4
for i,line in enumerate(refs.splitlines(),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ')
    before,ref=line.split(' DOI ')
    assert before.split('(2026). ')[1].split('. SD Lab LLC.')[0] in en
    assert r'\bref{'+ref+'}' in en
print('Metadata, English abstract, four direct references and DOI agree.')
