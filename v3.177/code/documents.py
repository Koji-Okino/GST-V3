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
assert head=="""Version: v3.177
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25716377
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25716318','25707401','25707388','25707361']
assert len(refs)==4
for i,(ref,v,id0) in enumerate(zip(refs,[176,175,174,173],records,strict=True),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0

assert '481 bounds' in desc and '4,353 of the 5,166 choices' in desc and '5,116' in desc
assert 'Proposition 1.' in tex and '**命題1**' in ja
assert 'Lemma.' in tex and '**補題**' in ja
assert len(re.findall(r'^\\sect\{',tex,re.M))==3
assert re.findall(r'^## (\d+)',ja,re.M)==list('123')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('1234')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('1234')
assert len(ja.splitlines())==778 and '10.5281/zenodo.25716377' in ja
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==60 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,61)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
for t in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in t)
assert 'GST_v3.177_distribution.zip' in readme
assert not any('research_draft' in v.lower() or 'research draft' in v.lower() for v in (tex,meta,readme,ja))
for i,(a,b) in enumerate(((3,12),(13,23),(24,34)),1):
    assert f'{i}. Pages {a}–{b}.' in readme and f'&{a}--{b}' in tex
assert '458 candidates' in desc and '54 fall within' in desc and '404 outside' in desc
assert 'following [1, (27)]' in tex and '[1, 式(27)直後の証明]' in ja
for v in (tex,ja):
    assert all(t in v for t in ['X=Y=0','Z+C_2=2','6,480','480',r'e-1\le M\le2k-3\le9'])
print('Three sections, four theorems, 60 paired displays, 778 Japanese lines and four references.')
assert {p.name:digest(p) for p in (base/'data').iterdir()}=={'eight176.tsv': '8dd6cc6ca07ba9e8a097faacf4763a04a89cf27a9fccdda74c5b8e6102a97948', 'five176.tsv': '4f70013e5dce5aab78e9b9a5229a0c6dba5f3d3363d05c1a20261812eb6fba8e', 'four176.tsv': '64b9598ba012cfb358a70ff6a82cf3e330ad0863a9a309a94a006ccbe1962209', 'gap176.tsv': 'd5ec181e852008c94955444734fa445faaedebc7a5dcb735caa973134cdb7e83', 'minimum163.txt': 'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e'}

lines=read('results/reverse177.log').splitlines()
assert len(lines)==7 and lines[-1].endswith('1980 843 603 58 1060')
for line in lines[:-1]:
    profile,*counts=line.split()
    assert r'\texttt{'+profile+'}&'+'&'.join(counts) in eq[7]
assert '15 720' in read('results/fiber177.log') and '720 traversals' in tex
assert read('results/fiber177.log').splitlines()[1:5]==[
    'Singleton signs, before / after label 2 / after label 1: 720 12 0',
    'Samples in (12): -12 -11 -21/2 -9 -8 -3 -3/2 2 5',
    'Local signs alone: 0 0 0 0 0 0 0 0 0',
    'Signs of r-r0 alone: 0 0 0 0 0 480 0 0 0']
assert '9/2 and 53/12' in read('results/sextics177.log') and '53/12' in tex and '53/12' in ja
rows=table('results/gap177.tsv')
assert len(rows)==465 and sum(r['status'] in ('retained','outside') for r in rows)==458
assert len(table('results/boundary177.tsv'))==59
new=table('results/five177.tsv')
assert len(new)==5166
for key in ['bound176','bound177']:
    counts=Counter(r[key] for r in new)
    assert '&'.join(str(counts[k]) for k in sorted(counts)) in eq[18]
moves=Counter((r['method'],r['bound176'],r['bound177']) for r in new if r['bound176']!=r['bound177'])
assert sum(moves.values())==481
for (method,a,b),n in moves.items():
    assert '&'+a+'&'+b+'&'+str(n)+r'&\text{'+method+'}' in eq[19]
for j,r in enumerate(table('data/eight176.tsv'),1):
    assert r'\texttt{'+r['profile']+'}&'+r['observed']+'&'+r['a']+','+r['b'] in tex
    assert r['profile']+' | '+r['observed']+' | '+r['a']+','+r['b'] in ja
    assert str(j)+'&('+','.join(r[k] for k in 'xsk')+')' in eq[32]
assert '11/6' in read('results/low177.log') and '3&7&5&3&9&27' in eq[57]
assert all(s in tex and s in ja for s in ['11/6','229','481','1,980','1,060','4,353','5,116'])
print('Five inherited inputs, 465 profiles, 5166 choices, 481 bounds and all short lists verified.')
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==35
        assert [e[2] for e in pdf.get_toc()]==[3,13,24]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25716377'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25716377']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.177' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert all('DRAFT' not in t for t in pages)

        assert 'Residual Degree at Least Eight' in pages[0] and '458 profiles' in pages[1]
        assert '1,980' in pages[8] and '1,060' in pages[8] and '720' in pages[8]
        assert 'Exactly12ofthe720' in dense(pages[7]) and '6,480' in pages[8] and 'admits480' in dense(pages[8])
        assert 'following[1,(27)]' in dense(pages[22])
        assert all(f'{a}–{b}' in dense(pages[0]) for a,b in [(3,12),(13,23),(24,34)])
        assert '111111122223323' in pages[9] and 'sextics177.py' in pages[11]
        assert 'witness177.py' in pages[19] and 'Proposition1.' in dense(pages[20])
        assert 'Theorem4.' in dense(pages[25]) and '11/6' in pages[33]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==469
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,61)))
        assert [line.strip() for line in pages[-1].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        for i,j in enumerate([3,13,24],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==6
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.177_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='e1dedce77516d1cfedc2b03c35affc1ab797f88bbbd207ed60edbaf4cc2cc9b6'
assert '2a91aeec2b60f7d7bb064d154bf8b4bb99fac423bf7f95fbeb3c6b0bf906e671' in readme
orig=inspect(main)
print('Singleton signs 720 to 12 to 0, separate fiber test, page ranges and citations verified.')
print('35 pages, 60 equation numbers, 469 parenthesis pairs, links and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 35 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='2a91aeec2b60f7d7bb064d154bf8b4bb99fac423bf7f95fbeb3c6b0bf906e671', 'TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
