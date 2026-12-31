"""Compare the English source, Japanese displays, catalogue, PDF and metadata."""
from rebuild import ROOT, PDF
import re
import csv
import fitz


def read(name):
    return (ROOT/name).read_text(encoding='utf-8')


doi='10.5281/zenodo.25416790'
mid='10.5281/zenodo.25416775'
prev='10.5281/zenodo.25416740'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.99','Publication date: 2026-12-21','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==8 and 'Tangent ratios' in keywords
assert len(ref.splitlines())==2
for i,(line,d) in enumerate(zip(ref.splitlines(),(prev,mid)),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace(' — ',' --- ').replace('DOI '+d,r'\bref{'+d+'}') in tex
assert all(x in desc for x in ['tangent ratios','2 × 9^16','18','7^15','integer','open','17 × 17','rank at least 16','2^(2^64)','2^60'])
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja and '2026\u5e7412\u670821\u65e5' in ja
for check in ('X-T^2=0', 'a+2T+4X=0', r'\Lambda=(R-2)T+(R^2-4)T^2', r'16\varepsilon^2(Y-\Lambda)^2', r'\beta,\alpha)\mapsto\beta(p)', r'\delta\psi', r'\zeta_j', r'd_T=\deg_T\mathcal A', r'\mathbf c^{(\nu)}', r'\tau>0'):
    assert check in tex and check in ja, check
for fn in ('REVIEW.md', 'README.md'):
    note=read(fn)
    assert '21 December 2026' in note and doi in note
assert not any(x in tex+ja for x in ('LEFT','ORBITS','TODO'))
assert not any(ord(c)<32 and c!='\n' for c in tex+ja)
print('Title, identifiers, preprint status, registration template and two references verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,48))
assert len(eq)==47 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
print('47 numbered displays match between the two sources.')
assert [f.name for f in ROOT.glob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==18 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,3,4,10,13,16]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in (doi,prev,mid)]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 18 pages, 6 bookmarks, 4 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Two projections with finite fibers}')[0].strip()
assert abstract.replace(' ','') in pages[0].replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '21 December 2026' in pages[i]
    assert 'DRAFT' not in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35 < x[0] < x[2] < page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('The abstract, page headers, dates and 47 equation numbers match the PDF.')
rows=list(csv.DictReader(read('results/charts.tsv').splitlines(),delimiter='\t'))
assert len(rows)==6 and sum(int(r['count']) for r in rows)==80
for field in ('order','C_G','C_K','count'):
    vals=[row[field] for row in rows]
    if field=='order':
        vals=[r'\mathrm{'+v+'}' for v in vals]
    assert '&'.join(vals) in eq[22],field
for number,value in [(29,2*9**16),(34,105710363656182600),(44,8*105710363656182600)]:
    assert str(value) in eq[number-1].replace(r'\,','')
    assert str(value) in read('results/perturb.log')
assert r'7^{15}=4\,747\,561\,509\,943' in tex and str(7**15) in read('results/perturb.log')
for name in ('code/model.py','code/perturb.py','code/matrix.py','results/endpoints.tsv'):
    assert name in tex and name in ja and (ROOT/name).is_file()
model=read('results/model.log')
stats=[tuple(map(int, row)) for row in re.findall(r': (\d+) polynomials, degree (\d+), l1 norm (\d+),',model)]
assert stats == [(18,4,54),(4,5,1179),(2,5,108),(18,4,102),(18,4,307)]
assert all(str(n) in tex and str(n) in ja for _,_,n in stats)
print('Chart signs, counts, dimension, model norms and fiber bounds verified against the recorded output.')
