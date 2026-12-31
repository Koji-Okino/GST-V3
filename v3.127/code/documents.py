"""Cross-check the two texts, provenance, residual table and metadata."""
import limit
import hashlib, json, re, sys, zipfile
from pathlib import Path
from poles126 import ROWS, ROOT as root
from mirror126 import reflection

def read(name):
    return (root / name).read_text(encoding="utf-8")


en, ja, meta = map(read, ("paper.tex", "PROOF_ja.md", "ZENODO.md"))
displays = re.findall(r"\\\[\n(.*?)\n\\\]", en, re.S)
assert len(displays) == 47 and displays == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert all(d.endswith(r"\tag{" + str(i) + "}") for i,d in enumerate(displays, 1))
assert en.count(r"\sect{") == len(re.findall(r"^## [1-6]\u3000", ja, re.M)) == 6
assert re.findall(r"\\key\{(Theorem [0-9]|Lemma [0-9]|Corollary)\.\}", en) == [
    "Theorem 1", "Theorem 2", "Theorem 3", "Theorem 4"]
assert re.findall(r"\*\*(\u5b9a\u7406[0-9]|\u88dc\u984c[0-9]|\u7cfb)\*\*", ja) == [
    "\u5b9a\u74061", "\u5b9a\u74062", "\u5b9a\u74063", "\u5b9a\u74064"]
assert "PREPRINT" in en and "DRAFT" not in en and "\u78ba\u5b9a\u7248" in ja and "\u521d\u7a3f" not in ja
assert len(ROWS)==165
orders=json.loads(read('data/remaining124.json'))
left=json.loads(read('data/remaining125.json'))
assert len(orders)==38 and len(left)==7
ids={orders.index(row):row for row in left}
assert list(ids)==[0,1,19,22,26,29,30]
mirror={i:orders.index([2,*reflection(w,d)]) for i,(r,w,d) in ids.items()}
assert mirror=={0:26,1:19,19:1,22:29,26:0,29:22,30:30}
reps=[i for i in ids if i<=mirror[i]]
assert reps==[0,1,22,30]
for i in reps:
    j=mirror[i]
    key=str(i)+r"&\mathtt{"+ids[i][1]+"}&"+ids[i][2]+"&"+str(j)+r"&\mathtt{"+ids[j][1]+"}"
    assert key in displays[1]
after=json.loads(read("data/remaining127.json"))
assert after==[row for i,row in ids.items() if i!=30]
assert {d for _,w,d in after}=={'IN','IO','LN','LO'}
assert all(mirror[i]!=i and mirror[mirror[i]]==i for i in ids if i!=30)
# Locate each printed row by its label and compare it to the recorded computation.
def row(number, label):
    rows = [r.strip().rstrip("\\") for r in displays[number-1].splitlines()
            if r.strip().startswith(label+'&')]
    assert len(rows) == 1, (number, label)
    return rows[0].split('&')[1:]


def log(key):
    return read('results/'+key+'.log')


for label,key in [(r'2^{28}', 'no127'), (r'3\cdot2^{36}', 'no127_replay')]:
    match = re.search(r'Nodes:?\s*(\d+) leaves:?\s*(\d+) depth:?\s*(\d+)', log(key))
    assert row(18,label) == [*match.groups(), '0']
for label,src,index in [(r'\text{before}','exception127',-2),(r'\text{after}','exception127',-1)]:
    ranks = [r.split()[index] for r in log(src).splitlines()]
    assert row(31,label) == ranks and len(ranks)==7
for i,label in enumerate(('R','S')):
    numbers = row(37,label)
    assert len(numbers)==7
    assert 'Local lower bounds: '+' '.join(numbers) in log('equalx127').splitlines()
    assert 'Full rational transforms '+label+' '+' '.join(numbers) in log('local127').splitlines()
assert row(39,'f_1') == ['99','w^2',r'\text{unused}']
assert row(39,'f_2') == ['100','w',r'\text{unused}']
assert row(39,'f_3') == ['61','w-5','s-15']
assert row(39,'f_7') == ['60','w-93','s-43']
assert r't^4(t-1)^6(3t^2-3t+1)^3(t^2-t-1)^{12}(t+1)^{23}' in displays[46]
for name in ('reflected127.py','local127.py','norm127.py'):
    assert name in en and name in ja and (root/'code'/name).is_file()
assert meta.split("\n\n",1)[0].splitlines()==[
    "Version: v3.127", "Publication date: 2026-12-24", "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25560016", "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC", "ORCID: 0009-0003-9273-9813"]
assert re.findall(r"^## (.*)$",meta,re.M)==["Title","Description","Keywords","References"]
assert "pdftitle={"+meta.split("## Title\n\n")[1].split("\n\n")[0]+"}" in en
assert "pdfkeywords={"+meta.split("## Keywords\n\n")[1].split("\n\n")[0]+"}" in en
summary=en.split(r"\subhead{Abstract}")[1].split(r"\subhead{Two independent restrictions}")[0].strip()
assert summary.replace(r"\ne "," ≠ ").replace("^2","²").replace("$","")==meta.split("## Description\n\n")[1].split("\n\n## Keywords")[0]
refs=meta.split("## References\n\n")[1].strip().splitlines()
assert len(refs)==3
for i,line in enumerate(refs,1):
    assert line.startswith(str(i)+". ") and line in ja
    body,doi=line[3:].split("DOI ")
    assert "["+str(i)+"] "+body.replace("\u2014","---")+r"\bref{"+doi+"}" in en
print("Matched 47 displays, six sections, four theorems, three references and metadata.")
print("Verified all four input orbits, six remaining orders in three classes and four possible pairs.")
print("Verified both coverings, seven rank pairs, fourteen local bounds and all four rows of (39).")
if len(sys.argv)==2:
    previous=Path(sys.argv[1])
    assert hashlib.sha256(previous.read_bytes()).hexdigest()=="afa2c9e1dad264c2adbc2c15376f5ce2a78f29971f4a116d17c3fc2fec813577"
    paths=["code/"+n+".py" for n in ["limit","cubics122","manifest","direction126","rows126","eliminate126","mirror126","poles126"]]+["data/remaining124.json","data/remaining125.json","results/cubics122.log","results/poles126.log"]
    with zipfile.ZipFile(previous) as z:
        for n in paths:
            assert z.read(n)==(root/n).read_bytes()
    print("Verified v3.126 final ZIP digest and twelve byte-identical files.")
else:
    assert len(sys.argv)==1
