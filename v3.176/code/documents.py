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
assert head=="""Version: v3.176
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25716318
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25707401','25707388','25707361']
assert len(refs)==3
for i,(ref,v,id0) in enumerate(zip(refs,[175,174,173],records,strict=True),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0
assert '465 candidates' in desc and '5,163 of the 5,166 choices' in desc
assert len(re.findall(r'^\\sect\{',tex,re.M))==3
assert re.findall(r'^## (\d+)',ja,re.M)==list('123')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('1234')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('1234')
assert len(ja.splitlines())==666 and '10.5281/zenodo.25716318' in ja
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==57 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,58)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
for t in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in t)
assert 'GST_v3.176_distribution.zip' in readme
print('Three sections, four theorems, 57 paired displays, 666 Japanese lines and three references.')
assert {p.name:digest(p) for p in (base/'data').iterdir()}=={'eight175.tsv': 'c93f6276df856280f13d2cea3cdae7bc62f008e0431f1425c0b3c7ae50bf1663', 'five175.tsv': '79a13282e561260e01e6796472b9342fb65e166042692f183356e89f513d994b', 'four175.tsv': '00b5584954ad9e329129cc2d44d08f289ed4de7b08eff319ceeb7460e0c752b3', 'gap175.tsv': '02aef3352d2ae5559f0cd2dedcc7f7847b726cd7591cb3da184d8ab1811ea61e', 'minimum163.txt': 'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e'}
for line in read('results/real176.log').splitlines():
    n,p,a,b,c=line.split()
    assert n+'&'+str(2*(int(n)//3+4-sum(map(int,p[:5]))))+r'&\texttt{'+p+'}&'+'&'.join([a,b,c]) in eq[11]
trials=[s.split() for s in read('results/real176.log').splitlines()]
assert len(trials)==12
assert sum(int(a) for n,p,a,b,c in trials)==32745
assert sum(int(b) for n,p,a,b,c in trials)==471 and all(c=='0' for n,p,a,b,c in trials)
assert sum(p[:5].count('1')*int(b) for n,p,a,b,c in trials)==2275
assert '32745 labelled allocations and 471 real multisets' in read('results/reverse176.log')
assert all(x in tex and x in ja for x in (r'r\lambda_j', r'\sum_{i=1}^r\lambda_{j_i}=1', '2,275','32,745','8/3','31/12'))
assert 'Normalized coefficient and rank checks (43)-(44): 280.' in read('results/gaps176.log')
rows=table('results/gap176.tsv')
assert len(rows)==478 and sum(r['status'] in ('retained','outside') for r in rows)==465
new=table('results/five176.tsv')
assert len(new)==5166
for key in ['bound175','bound176']:
    counts=Counter(r[key] for r in new)
    assert '&'.join(str(counts[k]) for k in sorted(counts)) in eq[12]
moves=Counter((r['method'],r['bound175'],r['bound176']) for r in new if r['bound175']!=r['bound176'])
names={'linear':'linear coefficients','matching':'matching heights','triples':'two overlapping triples','three-tests':'three simultaneous relations'}
assert sum(moves.values())==34
for (method,a,b),n in moves.items():
    assert r'\text{'+names[method]+'}&'+a+'&'+b+'&'+str(n) in eq[13]
for r in table('results/eight176.tsv'):
    assert r'\texttt{'+r['profile']+'}&'+r['observed']+'&'+r['a']+','+r['b']+'&'+','.join(r[k] for k in 'xsk') in eq[39]
assert '105' in read('results/gaps176.log')
assert '(12,12)' in eq[54] and '(11,10)' in eq[54] and '(36,21)' in eq[54]
assert '28*y^4/891' in read('results/local176.log')
print('Five inherited inputs, 478 profiles, 5166 bounds, 34 changes and short lists verified.')

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==28
        assert [e[2] for e in pdf.get_toc()]==[3,8,20]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25716318'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25716318']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.176' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert all('DRAFT' not in t for t in pages)
        assert '32,745' in pages[6] and '2,275' in pages[6]
        assert 'nonzero binomial coefficient' in pages[21] and 'positive integer' in pages[21]
        assert "Real Pole Signs at Gap Six" in pages[0]
        assert "111121222222322" in pages[3]
        assert "471 real multisets" in pages[6]
        assert "eight176.tsv" in pages[18]
        assert "105 gap classes" in pages[24]
        assert "local176.py" in pages[26]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==392
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,58)))
        assert [line.strip() for line in pages[-1].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        for i,j in enumerate([3,8,20],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==5
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.176_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='926e4487ee7e06a3c7b76f88a281d56fd40aa551c6b502f8a361da6ed9c21b70'
assert 'b944f168ca15cdddf8e00befe71bbe1a462886224f741a8e86872923ca4e2291' in readme
orig=inspect(main)
print('28 pages, 57 equation numbers, 392 parenthesis pairs, links and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 28 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='b944f168ca15cdddf8e00befe71bbe1a462886224f741a8e86872923ca4e2291', 'TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
