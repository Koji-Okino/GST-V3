"""Compare the English source, Japanese displays, catalogue, PDF and metadata."""
from rebuild import ROOT, PDF
import re
import json
import fitz


def read(name):
    return (ROOT/name).read_text(encoding='utf-8')


doi='10.5281/zenodo.25416757'
prev='10.5281/zenodo.25416740'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.97','Publication date: 2026-12-20','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==9 and "Finite fibers" in keywords
assert len(ref.splitlines())==1 and ref.startswith('1. Okino, K. (2026). ')
assert ref.endswith('DOI '+prev) and ref in ja
assert ref[3:].replace(' — ',' --- ').replace('DOI '+prev,r'\bref{'+prev+'}')==tex.split('[1] ')[-1].split('\\par}')[0].replace(r'\emph{','').replace('Parameters}.','Parameters.')
assert all(x in desc for x in ['real projective plane','Every fiber is finite','18','96','88','24','open'])
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert '\u521d\u7a3f' not in ja and 'DRAFT' not in tex
assert not any(x in tex+ja for x in ('LEFT','ORBITS','TODO'))
assert not any(ord(c)<32 and c!='\n' for c in tex+ja)
print('Title, identifiers, preprint status, registration template and one reference verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,40))
assert len(eq)==39 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
print('39 numbered displays match between the two sources.')
assert [f.name for f in ROOT.glob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==16 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,3,4,5,8,9,11,14,16]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in (doi,prev)]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 16 pages, 9 bookmarks, 3 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Three results}')[0].strip()
assert abstract.replace(' ','') in pages[0].replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '20 December 2026' in pages[i]
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('The abstract, page headers, dates and 39 equation numbers match the PDF.')
from collections import Counter
for name in 'ghE':
    line=next(x for x in read('results/projection.log').splitlines() if x.startswith(name+' raw degree'))
    a, b = line.split(' quotient degree / leading / constant ')
    terms=[name, a.split()[-1], *b.split()]
    assert '&'.join(terms) in eq[17] and ' '.join(terms) in pages[8]
assert '8, 8, 16, 16, 5' in pages[3]
assert '8 8 16 16 5' in read('results/centers.log')
for file in ('projection','check_alt'):
    assert '7588 12151' in read('results/'+file+'.log')
assert all(num in pages[8] and num in ja for num in ('7588','12151'))
assert 7588*pow(27230,1241-830,65537)%65537 == 12151
assert '106' in pages[12] and '170' in pages[12] and '266' in pages[12]
assert '495159' in pages[9] and '11388657' in pages[9]
assert 399*1241==495159 and 23*495159==11388657
assert '55050240' in pages[3] and '55050240' in read('results/point.log')
assert '276' in pages[12] and '372' in pages[12] and '41}' in eq[28]
print('Projection table, determinants, row degrees, example, fiber bounds and reflection degrees verified.')
for row in read('results/certcheck.tsv').splitlines()[1:]:
    i,w,_,_,m,r,h,q,d,s,t,c,_=row.split()
    cells=[i,m,r,h,q,d,c,s,t]
    assert ' '.join(cells) in pages[14] and '&'.join(cells) in eq[35]
assert 'Total 144 71 48 356 8 25 337 27' in pages[14]
records=[json.loads(s) for s in read('data/residual.jsonl').splitlines()]
assert ['h',3,'F',234] in records[0][5] and '234' in eq[34]
members=[]
for row in read('results/orbits.tsv').splitlines()[1:]:
    i,p,w,n,rows,method=row.split()
    if method=='residual':
        assert r'\mathtt{'+w+r'}&\{'+rows+r'\}' in eq[36] and w in pages[15]
        members.extend(rows.split(','))
    else:
        assert '&'.join([i,r'\mathtt{'+w+'}',n]) in eq[38]
        assert ' '.join([i,w,n]) in pages[15]
assert len(set(members))==len(members)==8 and eq[38].count(r'\mathtt')==24
inputs=[row.split() for row in read('results/endpoints.tsv').splitlines()[1:]]
for name,rows in [('Input',inputs),('Left',[row for row in inputs if row[-1]=='open'])]:
    counts=Counter(row[3] for row in rows)
    cells=[str(counts[k]) for k in 'AGKB BAGK GKBA ABGK BGKA GKAB'.split()]+[str(len(rows))]
    assert ' '.join([name]+cells) in pages[15]
    assert '&'.join(cells) in eq[37]
print('Certificate counts, excluded classes, finite orders and all 24 surviving representatives verified.')
