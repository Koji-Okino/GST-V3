"""Cross-check the two texts, provenance, residual table and metadata."""
import limit
import hashlib, json, math, re, sys, zipfile
from collections import Counter
from pathlib import Path
from poles126 import PROOFS, ROWS, difference, ROOT as root
from mirror126 import reflection
import ast

def read(name):
    return (root / name).read_text(encoding="utf-8")


en, ja, meta = map(read, ("paper.tex", "PROOF_ja.md", "ZENODO.md"))
displays = re.findall(r"\\\[\n(.*?)\n\\\]", en, re.S)
assert len(displays) == 45 and displays == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert all(d.endswith(r"\tag{" + str(i) + "}") for i,d in enumerate(displays, 1))
assert en.count(r"\sect{") == len(re.findall(r"^## [1-6]\u3000", ja, re.M)) == 6
assert re.findall(r"\\key\{(Theorem [0-9]|Lemma [0-9]|Corollary)\.\}", en) == [
    "Theorem 1", "Theorem 2", "Theorem 3", "Theorem 4"]
assert re.findall(r"\*\*(\u5b9a\u7406[0-9]|\u88dc\u984c[0-9]|\u7cfb)\*\*", ja) == [
    "\u5b9a\u74061", "\u5b9a\u74062", "\u5b9a\u74063", "\u5b9a\u74064"]
assert "PREPRINT" in en and "\u78ba\u5b9a\u7248" in ja and "DRAFT" not in en and "\u521d\u7a3f" not in ja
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
for label,values in [('i',reps),('word',[ids[i][1] for i in reps]),('doubles',[ids[i][2] for i in reps]),('mirror index',[mirror[i] for i in reps])]:
    t=displays[1].replace(r"\mathtt{","").replace("}","").replace(r"\text{","")
    assert label+"&"+"&".join(map(str,values)) in t


# Link each printed inequality in (3) to its exact integer certificate.
# Work only with this table's grammar: sums of signed multiples of letters.
def linear_form(expr):
    if expr == '0':
        return Counter()
    assert re.fullmatch(r'[+-]?\d*[A-Z](?:[+-]\d*[A-Z])*',expr),expr
    vec=Counter()
    for sign,n,c in re.findall(r'([+-]?)(\d*)([A-Z])',expr):
        vec[c]+=(-1 if sign=='-' else 1)*int(n or 1)
    return vec

def primitive_vector(v):
    g=math.gcd(*v.values())
    assert g
    return {k:n//g for k,n in v.items() if n}

def check_table(table):
    layout={}
    for line in table.splitlines():
        if not re.match(r'^(?:\d+&|&&&)',line):
            continue
        idx,pole,order,cell=line.split('&')
        if idx:
            key=(int(idx),pole)
            assert key not in layout and order.strip()==PROOFS[key][0]
            layout[key]=[]
        else:
            assert not pole and not order
        cell=cell.split(r'\\')[0].replace(r'\quad','').replace(' ','')
        for chain in cell.rstrip(',').split(','):
            terms=re.split('([<>])',chain)
            assert len(terms)>=3
            for left,op,right in zip(terms[::2],terms[1::2],terms[2::2]):
                a,b=(left,right) if op=='>' else (right,left)
                v=linear_form(a)
                v.subtract(linear_form(b))
                if '0' in (a,b):
                    # If coefficients sum to zero, nonnegative suffix sums
                    # express the form in increasing adjacent differences.
                    marks=PROOFS[key][0]
                    assert set(v)<=set(marks) and sum(v.values())==0
                    weights=[sum(v[c] for c in marks[j:]) for j in range(1,len(marks))]
                    assert min(weights)>=0 and max(weights)>0
                    continue
                layout[key].append(primitive_vector(v))
    assert layout.keys()==PROOFS.keys()
    for key,printed in layout.items():
        expected=[primitive_vector(difference(a,b)) for a,b,_,_ in PROOFS[key][2]]
        assert printed==expected,key
    assert sum(map(len,layout.values()))==14
    assert sum(row.count('<')+row.count('>') for row in table.splitlines())==16

check_table(displays[2])
# Simultaneous edits to both language versions could escape a text match.
# Reverse one inequality at a time and require the comparison to fail.
for sign in re.finditer('[<>]',displays[2]):
    reverse='>' if sign[0]=='<' else '<'
    altered=displays[2][:sign.start()]+reverse+displays[2][sign.end():]
    try:
        check_table(altered)
    except AssertionError:
        pass
    else:
        raise AssertionError('Undetected sign reversal at '+str(sign.start()))

assert meta.split("\n\n",1)[0].splitlines()==[
    "Version: v3.126", "Publication date: 2026-12-23", "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25530391", "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC", "ORCID: 0009-0003-9273-9813"]
assert re.findall(r"^## (.*)$",meta,re.M)==["Title","Description","Keywords","References"]
assert "pdftitle={"+meta.split("## Title\n\n")[1].split("\n\n")[0]+"}" in en
assert "pdfkeywords={"+meta.split("## Keywords\n\n")[1].split("\n\n")[0]+"}" in en
assert meta.split("## Description\n\n")[1].split("\n\n## Keywords")[0] == en.split(
    r"\subhead{Abstract}")[1].split(r"\subhead{Two questions about equality}")[0].strip()
refs=meta.split("## References\n\n")[1].strip().splitlines()
assert len(refs)==3
for i,line in enumerate(refs,1):
    assert line.startswith(str(i)+". ") and line in ja
    body,doi=line[3:].split("DOI ")
    assert "["+str(i)+"] "+body.replace("\u2014","---")+r"\bref{"+doi+"}" in en
print("Matched 45 displays, six sections, four theorems, three references and metadata.")
print("Verified 165 contrasts, 38 original indices, seven candidates and four reflection classes.")
print("Matched (3) to all 14 certificate targets and verified the two comparisons with zero.")
print("Rejected all 16 single reversals of inequality signs in (3).")
if len(sys.argv)==2:
    previous=Path(sys.argv[1])
    assert hashlib.sha256(previous.read_bytes()).hexdigest()=="876bf09e1418eb370c2654c2b4dbf5a5363b24d851013d9a217ca2ac7cc7851e"
    paths=["code/"+n+".py" for n in ["limit","cubics122","manifest"]]+["data/remaining124.json","data/remaining125.json"]
    def function(text,name):
        return ast.get_source_segment(text,next(x for x in ast.parse(text).body if isinstance(x,ast.FunctionDef) and x.name==name))
    with zipfile.ZipFile(previous) as z:
        for n in paths:
            assert z.read(n)==(root/n).read_bytes()
        for name,old,new in [("scale_rows","axes125","rows126"),("reflection","mirror","mirror126")]:
            assert function(z.read("code/"+old+".py").decode(),name)==function(read("code/"+new+".py"),name)
    print("Verified v3.125 final ZIP digest, five complete files and two function bodies.")
else:
    assert len(sys.argv)==1
