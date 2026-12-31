"""Check the two language versions, registration fields, tables and typesetting."""
from rebuild import ROOT, PDF, digest
import re
import csv
import fitz

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25416809'
deps=['10.5281/zenodo.'+n for n in ('25416740','25416757','25416775','25416790')]
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.100','Publication date: 2026-12-21','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==8 and 'Tangent ratios' in keywords
assert len(ref.splitlines())==4
for i,(line,d) in enumerate(zip(ref.splitlines(),deps),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace(' — ',' --- ').replace('DOI '+d,r'\bref{'+d+'}') in tex
assert all(x in desc for x in ['tangent ratios','7^16','18','7^15','integer','open','17 × 17','2 × 2'])
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja and '2026\u5e7412\u670821\u65e5' in ja
assert not any(x in tex+ja for x in ('LEFT','ORBITS','TODO'))
assert not any(ord(c)<32 and c!='\n' for c in tex+ja)
print('Title, identifiers, preprint status, registration template and four references verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,47))
assert len(eq)==46 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
assert all(old not in tex+ja for old in (r'\beta W&',r'\beta Z&',r'r_0=-V(p)',r'\cdot W&'))
for idx,expected in [(6,r'\Theta_3'),(27,r'FHLO(\omega-t)'),(28,r'\beta(t-1+\zeta)'),
                     (31,r'\mathbf Y'),(32,r'\gamma e+\rho T_*'),(33,r'2\gamma^2'),
                     (41,r'C_*,\mathbf Y'),(43,r'-c_C U_*'),(45,r'c_C\beta-\alpha'),
                     (46,r'\tau\in\{a,b\}')]:
    assert expected in eq[idx-1]
local=re.findall(r'^([GKM]) local determinant verified\. Complementary labels (\d) (\d) orientation (-?\d+)$',
                 read('results/fixed_marks.log'),re.M)
assert [r[0] for r in local]==list('GKM')
assert ','.join('('+r[1]+','+r[2]+')' for r in local) in tex
assert r'(\epsilon_G,\epsilon_K,\epsilon_M)=('+','.join(r[3] for r in local)+')' in eq[33]
assert 'Five intermediate columns in (14)' in read('results/compress.log')
print('46 numbered displays match between the two sources.')
print('Notation, the intermediate column check and the three determinant signs in (34) verified.')
assert [f.name for f in ROOT.glob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==14 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,6,7,10,12]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 14 pages, 6 bookmarks, 6 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Three fixed marks}')[0].strip()
assert abstract.replace(' ','') in pages[0].replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '21 December 2026' in pages[i]
    assert 'v3.100' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35 < x[0] < x[2] < page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('The abstract, page headers, dates and 46 equation numbers match the PDF.')
rows=list(csv.DictReader(read('results/charts.tsv').splitlines(),delimiter='\t'))
assert len(rows)==6 and sum(int(r['count']) for r in rows)==80
for field in ('order','C_G','C_K','count'):
    vals=[row[field] for row in rows]
    if field=='order':
        vals=[r'\mathrm{'+v+'}' for v in vals]
    assert '&'.join(vals) in eq[16],field
tests=re.findall(r'^([ABGK]{4}) G test (..) K test (..) orders (\d+)$',read('results/fixed_marks.log'),re.M)
assert len(tests)==6 and all(g==k and g[0]!=g[1] for _,g,k,n in tests)
assert [(o,n) for o,g,k,n in tests]==[(r['order'],r['count']) for r in rows]
for i,key in enumerate(['a','b']):
    assert key+'&'+'&'.join(g[i] for _,g,k,n in tests) in eq[16]
for number,value in [(37,7**16),(39,7**15)]:
    assert str(value) in eq[number-1].replace(r'\,','')
    assert str(value) in read('results/identities.log')
for name in ('code/catalogue.py','code/fixed_marks.py','code/compress.py'):
    assert name.replace('_',r'\_') in tex and name in ja and (ROOT/name).is_file()
table=list(csv.DictReader(read('results/compression.tsv').splitlines(),delimiter='\t'))
assert [(int(r['rank17']),int(r['rank2'])) for r in table]==[(17,2)]*2+[(16,1)]*2+[(15,0)]
assert all(r['det17']==r['formula'] for r in table)
assert sum(int(r['nullity']) for r in table)==4
assert '18 polynomials, degree 4' in read('results/model.log')
assert 'Delta 61, B 46, Q 2, N 8, row 6.' in read('results/row_lift.log')
print('Both sign rows, both cofactor signs, counts, determinant tests, row degrees and fiber bounds verified.')
for fn in ('REVIEW.md','README.md'):
    note=read(fn)
    assert '21 December 2026' in note and doi in note and 'v3.100' in note
assert digest(ROOT/PDF) in read('README.md')
assert len(re.findall(r'^\| [0-9]+ \|',read('REVIEW.md'),re.M))==15
assert '20 exact and 20 rejected' in read('results/row_lift.log')
assert 'full model rejects all 5' in read('results/projections.log')
print('Distribution digest in README, 15 review items and the auxiliary test counts verified.')
