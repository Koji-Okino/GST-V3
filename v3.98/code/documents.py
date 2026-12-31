"""Compare the English source, Japanese displays, catalogue, PDF and metadata."""
from rebuild import ROOT, PDF
import re
import json
import fitz


def read(name):
    return (ROOT/name).read_text(encoding='utf-8')


doi='10.5281/zenodo.25416775'
mid='10.5281/zenodo.25416757'
prev='10.5281/zenodo.25416740'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.98','Publication date: 2026-12-20','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==8 and 'Real projective line' in keywords
assert len(ref.splitlines())==2
for i,(line,d) in enumerate(zip(ref.splitlines(),(prev,mid)),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace(' — ',' --- ').replace('DOI '+d,r'\bref{'+d+'}') in tex
assert all(x in desc for x in ['real projective line','at most one','18','80','88','22','open'])
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert not any(x in tex+ja for x in ('LEFT','ORBITS','TODO'))
assert not any(ord(c)<32 and c!='\n' for c in tex+ja)
print('Title, identifiers, preprint status, registration template and two references verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,39))
assert len(eq)==38 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
print('38 numbered displays match between the two sources.')
assert [f.name for f in ROOT.glob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==16 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,3,6,8,10,13]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in (doi,prev,mid)]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 16 pages, 6 bookmarks, 4 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{From two parameters to one}')[0].strip()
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
print('The abstract, page headers, dates and 38 equation numbers match the PDF.')
from collections import Counter
stats=read('results/certcheck.tsv').splitlines()[1:]
records=[json.loads(s) for s in read('data/residual.jsonl').splitlines()]
assert len(records)==len(stats)==4
totals=[0]*9
for index,(line,record) in enumerate(zip(stats,records),1):
    i,w,b,mult,_,_,m,r,h,q,d,s,t,c,n=line.split()
    S,u,j,k,power,weight=map(str,record[-1])
    assert record[0]==int(i) and record[2]==w and b==power and weight==mult
    cells=[str(index),i,r'\mathtt{'+w+'}',S,u,j,k,b,mult]
    assert '&'.join(cells) in eq[32] and mult in pages[14]
    vals=[m,r,h,q,d,c,s,t,n]
    totals=[a+int(v) for a,v in zip(totals,vals)]
    cells=[str(index)]+vals
    assert '&'.join(cells) in eq[33] and ' '.join(cells) in pages[14]
assert totals==[282,103,94,444,5,22,316,133,39842]
assert 'Total '+' '.join(map(str,totals)) in pages[14]
assert '&'.join(map(str,totals)) in eq[33]
assert sum(totals[:6])+4==954 and '954 changes' in read('results/weight_tests.log')
projection = read('results/projection.log').splitlines()
trace = read('results/trace_check.log').splitlines()
assert '120' in pages[11] and '120' in projection[6]
assert 'degree seven' in pages[11] and '27 counts' in pages[11]
assert projection[0] == ('Trace forms for a repeated-root example: 7 distinct complex roots including '
                         '3 real roots. All 27 sign counts agree with isolation.')
assert trace[0] == 'Original deg Q 7 real roots 3 sign counts 27 attainable patterns 5'
assert trace[-1] == 'All 153 signatures and sign counts agree. All interval tests passed.'
for j in range(2,6):
    assert projection[j] == f'Example only. Step {j} degree {j} n 1 leading coefficient 1'
print('Trace example, sign-count logs and four test-curve leading coefficients verified.')
assert '19-1>9' in read('results/proof_checks.log')
members=[]
for row in read('results/orbits.tsv').splitlines()[1:]:
    i,p,w,n,rows,method=row.split()
    if method=='triangle':
        assert r'\mathtt{'+w+r'}&\{'+rows+r'\}' in eq[35] and w in pages[15]
        members.extend(rows.split(','))
    else:
        assert '&'.join([i,r'\mathtt{'+w+'}',n]) in eq[37]
        assert ' '.join([i,w,n]) in pages[15]
assert len(set(members))==len(members)==8 and eq[37].count(r'\mathtt')==22
inputs=[row.split() for row in read('results/endpoints.tsv').splitlines()[1:]]
for name,rows in [('Input',inputs),('Left',[row for row in inputs if row[-1]=='open'])]:
    counts=Counter(row[3] for row in rows)
    cells=[str(counts[k]) for k in 'AGKB BAGK GKBA ABGK BGKA GKAB'.split()]+[str(len(rows))]
    assert ' '.join([name]+cells) in pages[15]
    assert '&'.join(cells) in eq[36]
print('Certificate counts, excluded classes, finite orders and all 22 surviving representatives verified.')
