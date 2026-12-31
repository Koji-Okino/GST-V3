"""Check bilingual displays, examples, counts, references, and PDF structure."""
import re
from rebuild import ROOT, PDF
import fitz
if not __debug__:
    raise RuntimeError('Enable assertions')
def read(f):
    return (ROOT / f).read_text(encoding='utf-8')

doi='10.5281/zenodo.25384331'
prior=['10.5281/zenodo.25384311','10.5281/zenodo.25384283']
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,description,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.94','Publication date: 2026-12-20','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']

assert title in tex and title in ja and orcid in ja
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert "v3.94 input rows 794, 816, 854 and 855" in tex
assert "v3.94 \u306e\u5165\u529b\u8868\u306e\u7b2c794\u3001816\u3001854\u3001855\u884c" in ja
assert keywords in tex and len(keywords.split(', '))==8
assert len(ref.splitlines())==2
for i,(r,k) in enumerate(zip(ref.splitlines(),prior),1):
    assert r.startswith(str(i)+'. Okino, K. (2026). Generative Structural Theory v3.'+str(94-i))
    assert r.endswith('DOI '+k) and r in ja
    assert r[3:].replace('DOI '+k,r'\bref{'+k+'}') in tex
assert all(s in description for s in ['702','872','134','738','162','open','568','149'])
assert "Vieta's formulas" in keywords
for s in [doi,*prior,'SD Lab LLC','872','702','568','149','134','170','2,115','17,431']:
    assert s in ja and s in tex,s
summary=tex.split(r'\subhead{Abstract}',1)[1].split(r'\subhead{The degree-nine obstruction}',1)[0]
summary_ja=ja.split('## ',2)[1]
for s in [summary,summary_ja]:
    assert all(v in s for v in ['149','568','872','134','170'])
assert PDF=='GST_v3.94_EN.pdf' and [f.name for f in ROOT.glob('*.pdf')]==[PDF]
print('Metadata, two references and both manuscript identifiers verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,50))
assert len(eq)==49 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
print('49 numbered displays match between the two sources.')
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==15 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,3,5,7,9,11,13,15]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in (doi,*prior)]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 15 pages, 8 bookmarks, 4 links and',len(fonts),'embedded fonts.')
first=' '.join(pdf[0].get_text().split())
assert ' '.join(summary.split()) in first
print("Both abstracts and the description report 149 certificates and 568 moment exclusions.")
seen=[]
for page in pdf:
    assert 'PREPRINT' in page.get_text() and '20 December 2026' in page.get_text()
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
flow=read('results/flow.tsv').splitlines()[1:]
assert len(flow)==8
last=' '.join(pdf[14].get_text().split())
for row in flow:
    p,q,n,_,_,x,k=row.split()
    cells=[p,q,n,x,k]
    assert ' '.join(cells) in last,cells
    assert '| '+' | '.join(cells)+' |' in ja
    assert '&'.join([r'\texttt{'+p+'}',r'\texttt{'+q+'}',n,x,k])+r'\\' in tex
assert 'Total 872 702 170' in last
print('PDF tags 1 to 49 and all 8 flow rows verified in both manuscripts and PDF.')
words=[v.split()[1] for v in read('data/survivors.txt').splitlines()]
assert words[100:102]==['AjOgBhL','AlHbGoJ']
for w in words[100:102]:
    assert w in tex and w in ja and w in pdf[12].get_text(),w
print('Signed reversal example in rows 101 and 102 verified.')
for page in pdf:
    for x0,y0,x1,y1,*_ in page.get_text('blocks'):
        assert 48 < x0 < x1 < page.rect.width-45, (page.number,x0,x1)
        assert 14 < y0 < y1 < page.rect.height-12
print('All extracted text blocks fit within the page margins.')
# Compare the published coefficients, entries and remainders with the exact run.
from ast import literal_eval
from project import FACTORS,POWERS
def compact(n):
    return re.sub(r'\s+|\\\\|\\hspace\{18mm\}', '', eq[n-1])
for h in FACTORS[-2:]:
    assert str(h).replace(' ','') in compact(26).replace('&','')
for line in POWERS:
    assert '&'+'&'.join(map(str,line)) in compact(27)
nv=nu=0
for row in read('results/path.log').splitlines():
    if row.startswith('Prime '):
        r=re.fullmatch(r'Prime (\d+) z (\d+) degrees (\[.*?\]) v (\[.*?\])',row)
        prime,z,deg,roots=r.groups()
        lhs='&'+prime+'&'+z+'&('+','.join(map(str,literal_eval(deg)))+')&'
        vals=','.join(map(str,literal_eval(roots))) or r'\varnothing'
        assert lhs+vals in compact(29)
        nv+=1
    elif row.startswith('  v '):
        v=row.split()[1]
    elif row.startswith('    u '):
        u=row.split()[1]
        if 'monic O' in row:
            a,b=row.split("monic O ")[1].split(" remainder ")
            q=literal_eval(a)
            assert q[0]==1
            end=[2,q[1],q[2],literal_eval(b)[0]]
        else:
            assert row.endswith("common degree 0")
            end=[0,'-','-','-']
        assert '&'.join(map(str,[z,v,u]+end)) in compact(31)
        nu+=1
assert (nv,nu)==(5,7)
print("Both coefficient lists, both power rows, five specializations and seven final rows agree.")
