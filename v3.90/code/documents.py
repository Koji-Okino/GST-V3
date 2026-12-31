"""Check metadata, parallel displays, table rows, navigation, links and fonts."""
from pathlib import Path
import re
import fitz
from rebuild import ROOT,PDF
if not __debug__: raise RuntimeError("Enable assertions")
def read(s):return (ROOT/s).read_text(encoding='utf-8')
zen,tex,ja=map(read,['ZENODO.md','paper.tex','PROOF_ja.md'])
assert zen.splitlines()[:7]==['Version: v3.90','Publication date: 2026-12-20','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25361330','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall(r'^## (.*)$',zen,re.M)==['Title','Description','Keywords','References']
title,keywords,ref=[zen.split('## '+key+'\n\n')[1].splitlines()[0] for key in ('Title','Keywords','References')]
assert title in ja and title in tex and keywords in tex and ref in ja
assert ref.startswith('1. Okino, K. (2026).') and ref.endswith('DOI 10.5281/zenodo.25361301')
assert '10.5281/zenodo.25361330' in ja and '2026\u5e7412\u670820\u65e5' in ja
def displays(p,t):return [v.strip() for v in re.findall(p,t,re.S)]
a=displays(r'\\\[(.*?)\\\]',tex)
b=displays(r'\$\$(.*?)\$\$',ja)
assert len(a)==119 and a==b
print('All',len(a),'mathematical displays match in the English and Japanese sources.')
tags=re.findall(r'\\tag\{(\d+)\}',tex)
assert tags==list(map(str,range(1,28)))
rows=[tuple(line.split()) for line in read('results/candidates.txt').splitlines()]
assert len(rows)==17
for p,q,n in rows:
    assert f'{p}}} & \\texttt{{{q}}} & {n}\\\\' in tex
    assert f'| {p} | {q} | {n} |' in ja
for w in read('results/orbits.txt').splitlines():
    assert r'\mathtt{'+w+'}' in tex and r'\mathtt{'+w+'}' in ja
# Bind the printed degrees to the split order from (2) and to the
# actual catalogue. Equality of two translations alone is insufficient.
from itertools import combinations
edges = [''.join(ab) for ab in combinations('12345',2)]
splits = list('12345')+edges
catalogue = {p:(q,n) for p,q,n in map(str.split,read('data/candidates.txt').splitlines())}
normal_rows = []
for p,ij,rs in [('110001222222022','34','12'),
                ('111100122122122','12','34'),('111100221221122','12','34')]:
    q,n = catalogue[p]
    r,s = rs
    m = dict(zip(splits,map(int,p)))
    internal = [rs,r+'5',s+'5']
    degrees = [9-sum(w for t,w in m.items() if len(set(t)&set(e)) != 1)
               for e in internal]
    assert degrees == [int(q[edges.index(e)]) for e in internal]
    triple = '('+','.join(map(str,degrees))+')'
    row = r'\mathtt{'+p+'}'+'&'+ij+'&'+rs+'&'+n+'&'+triple
    assert tex.count(row)==1 and ja.count(row)==1, (p,triple)
    normal_rows.append(p+ij+rs+n+triple)
for source in (tex,ja):
    assert r'(q_{34},q_{35},q_{45})=(2,0,2)' in source
    assert r'F_0\mid P' in source and r'X\mid L' in source
    assert r'F\mid P' not in source and r'q_{rs}=0' not in source
    assert r'\operatorname{Res}_x(P_\xi,F)=-324' in source
    assert r'\det N_2=9K(h^2-12h-21)' in source
    assert r'I_2M_0<0' in source and r'g(2)^2\equiv4/3\equiv6' in source
with fitz.open(ROOT/PDF) as doc:
    table = ''.join(doc[2].get_text().split())
    assert all(table.count(r)==1 for r in normal_rows)
    print('Checked Section 2 in both sources and the PDF against all three residual triples from (3).')
    assert '2000000202' in doc[6].get_text()
    assert 'A second test at the exceptional value' in doc[7].get_text()
    assert '111100221221122' in doc[8].get_text()
    assert doc.metadata['title']==title and doc.metadata['author']=='Koji Okino'
    assert doc.metadata['keywords']==keywords
    assert len(doc)==27 and len(doc.get_toc())==11
    assert len(re.findall(r'\\sect\{',tex))==11
    links={link['uri']for pg in doc for link in pg.get_links() if 'uri' in link}
    assert links=={'https://doi.org/10.5281/zenodo.25361330','https://doi.org/10.5281/zenodo.25361301','https://orcid.org/0009-0003-9273-9813'}
    fonts={font[0] for page in doc for font in page.get_fonts()}
    assert all(doc.extract_font(x)[-1] for x in fonts)
    seen=[]
    for pg in doc:
        assert 'PREPRINT' in pg.get_text() and '20 December 2026' in pg.get_text()
        for block in pg.get_text("dict")['blocks']:
            for ln in block.get("lines",[]):
                eq=re.fullmatch(r"\((\d+)\)",''.join(s['text']for s in ln['spans']).strip())
                if eq and ln['bbox'][0]>500: seen.append(eq.group(1))
    assert tags==seen,seen
    last=' '.join(doc[-1].get_text().split())
    for row in rows:assert ' '.join(row) in last,row
    print('Verified 17 table rows, 14 source representatives, 27 PDF equation tags,',len(doc),
          'pages,',len(doc.get_toc()),'bookmarks,',len(links),'link targets and',len(fonts),'embedded font objects.')
