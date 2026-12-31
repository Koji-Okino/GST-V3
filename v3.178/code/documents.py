"""Distribution checks, with optional comparison against fresh TeX builds."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse, csv, re
from collections import Counter
from hashlib import sha256
import pymupdf as fitz

base=Path(__file__).resolve().parents[1]
def read(name):
    return (base/name).read_text(encoding="utf8")
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def dense(s):
    return "".join(s.split())
def table(p):
    return list(csv.DictReader(read(p).splitlines(),delimiter='\t'))
tex=read('paper.tex')
ja=read('PROOF_ja.md')
meta=read('ZENODO.md')
readme=read('README.md')
assert re.findall(r'^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
head,title,desc,keys,bib=re.split(r'\n\n## [^\n]+\n\n',meta.strip())
assert head=="""Version: v3.178
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25716383
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25716377','25716318','25707401','25707388','25707361']
assert len(refs)==5
for i,(ref,v,id0) in enumerate(zip(refs,[177,176,175,174,173],records,strict=True),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0

assert 'height by one' in desc and 'explicit octic' in desc
assert '458 to 456' in desc and '54 to 52' in desc
assert '[4, Section 4, (42)]' in tex and '[4, 第4節、式(42)]' in ja
assert '(35)--(44)' in tex and '式(35)～(44)' in ja
assert 'X+Y-W,Y+Z,Z,Z-W,0' in tex and 'X+Y-W,Y+Z,Z,Z-W,0' in ja
assert 'Inverse indicator frame and both quartic divisors' in read('results/frame178.log')
assert 'Research draft' not in readme and '初稿' not in ja
assert 'parity178.py' in readme and 'parity178.py' in tex and 'parity178.py' in ja
assert 'Proposition 1.' in tex and '**命題1**' in ja
assert 'Corollary.' in tex and '**系**' in ja
assert len(re.findall(r'^\\sect\{',tex,re.M))==4
assert re.findall(r'^## (\d+)',ja,re.M)==list('1234')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('1234')
assert re.findall(r'^\*\*定理(\d+)\*\*',ja,re.M)==list('1234')
assert len(ja.splitlines())==646 and '10.5281/zenodo.25716383' in ja
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==46 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,47)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
for t in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in t)
assert 'GST_v3.178_distribution.zip' in readme
ranges=[(3,9),(10,14),(15,20),(21,31)]
for i,(a,b) in enumerate(ranges,1):
    assert f'{i}. Pages {a}–{b}.' in readme and f'&{a}--{b}' in tex
assert all(s in tex and s in ja for s in ['11/6','2,792','6,710','456','404',r'\mu(J_p)\le e_p','100001222122221'])
print('Four sections, four theorems, one proposition, one corollary, 46 paired displays, 646 Japanese lines and five references.')
assert {p.name:digest(p) for p in (base/'data').iterdir()}=={'boundary177.tsv': '1b9a9b907601f5feffa0cad80ceea95a5eb7cdcd361c1b9a122cd09f3db2f287', 'five177.tsv': 'dc85b3f3ca9dc5e2e8ad7b42a46ccf046da54b532ec1bff84e7cb84f2e9d4fdc', 'gap177.tsv': 'b317e3aa77486cfacbb0b54bb2b612fe0d09cdf728b13a64599ef82bc2e4e2d7', 'minimum163.txt': 'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e', 'seven177.tsv': 'f92075a2a75016ff0f3c2364c1c7192dea1d7e1e1d164d8fc24e1db6749781c8'}

for i,line in enumerate(read('results/real178.log').splitlines()[1:],1):
    p,*values=line.split()
    assert p in eq[21] and r'\texttt{'+p+'}&'+'&'.join(values) in eq[24]
for i,line in enumerate(read('results/realextra178.log').splitlines()[1:],1):
    p,*values=line.split()
    assert p in eq[26] and str(i)+'&'+'&'.join(values) in eq[27]
rev=[tuple(map(int,line.split()[1:])) for line in read('results/reverse178.log').splitlines()[1:]]
assert tuple(map(sum,zip(*rev)))==(1350,7628,1877,2792,6710)
assert 'Full-rank minors: 190' in read('results/ideals178.log')
assert '11/6' in read('results/small178.log')
assert 'ratio 16' in read('results/frame178.log')
gap=table('results/gap178.tsv')
assert len(gap)==458 and sum(r['status'] in ('retained','outside') for r in gap)==456
lower=table('results/boundary178.tsv')
prior=table('data/boundary177.tsv')
assert len(lower)==57 and len(prior)==59
for old,new,profile in [(55,454,'111132332332422'),(58,457,'111223412423331')]:
    assert prior[old-1]['profile']==gap[new-1]['profile']==profile
    assert prior[old-1]['status']=='retained' and gap[new-1]['status']=='real'
    assert all(r['profile']!=profile for r in lower)
    assert profile in desc and f'| {profile} | {old} | {new} |' in readme
assert Counter(r['status'] for r in gap)=={'real':2,'outside':404,'retained':52}
parity=read('results/parity178.log').splitlines()
assert parity[2]=='Histogram (D, changes) [((4, 4), 16), ((4, 6), 400)]'
walks=[line.split() for line in parity[1:] if line[0].isdigit()]
assert len(walks)==5
assert [row[0] for row in walks]==[line.split()[0] for line in read('results/reverse178.log').splitlines()[1:]]
assert [list(map(int,row[1:4]+row[5:6])) for row in walks]==[list(r[:4]) for r in rev]
assert sum(int(entry) for row in walks for entry in row[6:9])==2400
assert sum(int(row[5]) for row in walks)-2400==392
assert all(x in tex and x in ja for x in ['2,400','392'])
print('Exclusion IDs, three traversal counts, thresholds and inverse frame verified.')
for n in ('12','15'):
    row=Counter(int(r['E']) for r in gap if r['n']==n and r['status']!='real')
    assert n+'&'+'&'.join(str(row[i]) for i in range(4,13,2))+'&'+str(row.total()) in eq[28]
five=table('data/five177.tsv')
counts=Counter(r['bound177'] for r in five)
assert len(five)==5166 and '&'.join(str(counts[k]) for k in sorted(counts)) in eq[29]
last=table('results/seven178.tsv')
assert len(last)==50 and sum(r['case']=='paired' for r in last)==31
for r in last:
    if r['case']=='eight':
        assert r'\texttt{'+r['profile']+'}&'+r['observed']+'&'+r['a']+','+r['b'] in tex
        assert r['profile']+' | '+r['observed']+' | '+r['a']+','+r['b'] in ja
print('Five inherited inputs, profile tables, records, counts and selected identities verified.')
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==32
        assert [e[2] for e in pdf.get_toc()]==[3,10,15,21]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25716383'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25716383']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.178' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert all('DRAFT' not in t for t in pages)

        assert 'Local Generator Bounds' in pages[0]
        assert all(f'{a}–{b}' in dense(pages[0]) for a,b in ranges)
        for i,j in enumerate([3,10,15,25],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        assert 'Proposition1.' in dense(pages[21]) and 'Corollary.' in pages[29]
        assert '2,792' in pages[19] and '6,710' in pages[19]
        assert '11/6' in pages[12] and 'eight' in pages[30]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==510
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,47)))
        assert [line.strip() for line in pages[-1].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==7
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.178_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='01a9c60434a878dc52547cf31b312650c3af10872b30745e5dbdb0bd96c9d911'
assert '90a3f59a72aa7a365888304a16a31a38e204c90e8637960e85625d70653e5473' in readme
orig=inspect(main)
print('32 pages, 46 numbers, 510 parenthesis pairs, links, guide, references and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 32 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='90a3f59a72aa7a365888304a16a31a38e204c90e8637960e85625d70653e5473', 'All content checks passed. TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
