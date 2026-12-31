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
assert head=="""Version: v3.175
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25707401
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25707388','25707361']
assert len(refs)==2
for i,(ref,v,id0) in enumerate(zip(refs,[174,173],records),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0
assert len(ja.splitlines())==518
assert '199 profiles to 74' in desc and '404 profiles' in desc
assert '478 of the original 603' in desc
assert all('research_draft' not in t and 'RESEARCH DRAFT' not in t
           for t in (readme, tex, meta, ja))
for phrase in (r'38n-264+19E',r'2h-2+3a_k',r'6WZ',r'k=w=6',r'\deg L\ge E/2',
               r'\omega\wedge\mathrm d\omega=-V',r'\mathbf1_{\{r,s\}',
               r'\delta_p',r'\operatorname{ord}_p\sigma+\delta_p'):
    assert phrase in tex and phrase in ja,phrase
assert '48/48' in read('results/block175.log')
assert 'Direct coverage at E=2' in read('results/profilecheck175.log')
assert 'Full local orders for (42)' in read('results/contact175.log')
assert len(re.findall(r'^\\sect\{',tex,re.M))==4
assert re.findall(r'^## (\d+)',ja,re.M)==list('1234')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('1234')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('1234')
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==45 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,46)]

assert all(line.count('$')%2==0 for line in ja.splitlines())
for t in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in t)
assert '\u7814\u7a76\u521d\u7a3f' not in ja and '10.5281/zenodo.25707401' in ja
assert r'\key{Corollary.}' in tex and '**\u7cfb**' in ja
for i,term in [(4,'C_X(f_i)'),(7,'d-E'),(9,'012224333112011'),
               (13,'Q_{pq}'),(16,'3r+1'),(18,r'r^{12}(r-1)^8(r+1)^{12}'),
               (26,'c_j'),(30,"H'-r P B"),(33,'1+H-(n-g)/3'),
               (42,r'\tfrac12'),(44,r'\mathcal E(I)'),(45,'83-73=10')]:
    assert term in eq[i-1]
assert 'GST_v3.175_distribution.zip' in readme
print("Four sections, four theorems, one corollary, 45 paired displays, 518 Japanese lines and two references.")
hashes={'collisions174.tsv': 'ae98c6af58db3c8e67134904452414d4f61fc3632c76599ebf47619d3c2f138f', 'eight174.tsv': '69f9eafa98f20ed848ff35b8c18ebe1872756b0d17bde0900b851bd05a6e0f46', 'five174.tsv': '2a04a55bff31716783a349aa042b531255ddafbecc6ccf620bc6db7e838ef8fc', 'minimum163.txt': 'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e'}

assert {p.name:digest(p) for p in (base/'data').iterdir()}==hashes
old=table('data/five174.tsv')
new=table('results/five175.tsv')
assert len(old)==len(new)==5166
for rows,key in [(old,'bound174'),(new,'bound175')]:
    counts=Counter(r[key] for r in rows)
    assert '&'.join(str(counts[k]) for k in sorted(counts)) in eq[19]
moves=Counter((r['method'],r['bound174'],r['bound175']) for r in new if r['bound174']!=r['bound175'])
assert len(moves)==6 and sum(moves.values())==242
names={'shared':'shared height','mixed':'one and two records','distinct':'distinct heights','two-triples':'two triples'}
for (method,a,b),n in moves.items():
    assert r'\text{'+names[method]+'}&'+a+'&'+b+'&'+str(n) in eq[20]
low=table('results/gap175.tsv')
assert len(low)==603
for n in ('12','15'):
    f=Counter(r['status'] for r in low if r['n']==n)
    assert '&'.join(map(str,[n,sum(f.values()),f['outside'],f['residue'],f['parity'],f['elimination'],f['outside']+f['retained']])) in eq[18]
assert all(r['profile'] in eq[8] for r in low if r['E']=='2')
assert '102, 94, 268' in read('results/exclude111233.log')
assert '73 83 minimal generators 10' in read('results/block175.log')
print("Four inherited inputs, 603 profiles, 5166 bounds, six improvement counts and local lengths verified.")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==22
        assert [e[2] for e in pdf.get_toc()]==[2,5,10,16]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25707401'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25707401']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.175' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert 'DRAFT' not in raw and 'PREPRINT' in raw
        assert 'Why the two rows in (10) suffice' in pages[8]
        assert 'Injectivity.' in pages[16] and 'Local type' in pages[19]
        assert 'Both classes' in pages[20]
        assert 'witnesses175.tsv' in pages[14] and '012224333112011' in pages[4]
        assert 'block175.py' in pages[20] and '83' in pages[20]
        assert 'contact175.py' in pages[19] and 'exclude111233.py' in pages[8]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==284
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,46)))
        assert [line.strip() for line in pages[-1].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        for i,j in enumerate([2,5,10,16],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==4
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.175_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='8eb65e90671ccd6cea8289dde6c3a99ea525b053f10e0e66e66a9b37ade347ac'
assert '8544cfbdfaf980a0fdeb407e3c444df0abfb7e65f761bf5b9bdd8b5585a1fefe' in readme
orig=inspect(main)
print('22 pages, 45 equation numbers, 284 parenthesis pairs, links and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 22 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='8544cfbdfaf980a0fdeb407e3c444df0abfb7e65f761bf5b9bdd8b5585a1fefe', 'TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
