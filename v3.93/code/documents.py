"""Check bilingual displays, examples, counts, references, and PDF structure."""
import re
from rebuild import ROOT, PDF
import fitz
if not __debug__:
    raise RuntimeError('Enable assertions')
def read(f):
    return (ROOT / f).read_text(encoding='utf-8')

doi='10.5281/zenodo.25384311'
prior=['10.5281/zenodo.25384283','10.5281/zenodo.25384244']
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,description,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.93','Publication date: 2026-12-20','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and ja.startswith('# '+title+'\n')
assert keywords in tex and len(keywords.split(', '))==8
assert len(ref.splitlines())==2
for i,(r,k) in enumerate(zip(ref.splitlines(),prior),1):
    assert r.startswith(str(i)+'. Okino, K. (2026). Generative Structural Theory v3.'+str(93-i))
    assert r.endswith('DOI '+k) and r in ja
    assert r[3:].replace('DOI '+k,r'\bref{'+k+'}') in tex
assert all(s in description for s in ['338','1,210','872','134','open','path','Vieta'])
for s in [doi,*prior,orcid,'SD Lab LLC','Koji Okino','1,210','338','872']:
    assert s in ja and s in tex
assert '\u78ba\u5b9a\u7248\u3000\u548c\u6587\u8a3c\u660e\u30002026\u5e7412\u670820\u65e5' in ja
assert all("Vieta's" in s for s in [description,keywords,tex])
assert meta.count("Vieta's")==2 and 'Vieta\u2019s' not in meta
assert '66 integer certificates' in description and '256 of the 1,210' in description
assert re.findall(r'\d[\d,]*\d',description.split('Across all ten profiles, ')[1])==[
    '66','256','1,210','12','14','56','338','872','134']
summary=tex.split(r'\subhead{Abstract}',1)[1].split(r'\subhead{The graph}',1)[0]
summary_ja=ja.split('### ',2)[1]
for s in [summary,summary_ja]:
    assert all(v in s for v in ['66','256','1,210','338','872'])
assert '66 integer certificates based on root sums' in summary
assert '8' in summary_ja and 'Eight profiles' in summary
assert PDF=='GST_v3.93_EN.pdf' and [f.name for f in ROOT.glob('*.pdf')]==[PDF]
print('Metadata, two references and both manuscript identifiers verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,38))
assert len(eq)==37 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
print('37 numbered displays match between the two sources.')
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==13 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,3,4,5,6,8,9,12]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in (doi,*prior)]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 13 pages, 8 bookmarks, 4 links and',len(fonts),'embedded fonts.')
first=' '.join(pdf[0].get_text().split())
assert ' '.join(summary.split()) in first
print("Both abstracts and the description report 66 certificates, 256 orders and 338 total exclusions.")
seen=[]
for page in pdf:
    assert 'PREPRINT' in page.get_text() and '20 December 2026' in page.get_text()
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
flow=read('results/flow.txt').splitlines()
assert len(flow)==10
page12=' '.join(pdf[11].get_text().split())
for row in flow:
    p,q,n,*_,x,k=row.split()
    d=str(sum(map(int,p[:5])))
    cells=[d,p,q,n,x,k]
    assert ' '.join(cells) in page12,cells
    assert '| '+' | '.join(cells)+' |' in ja
    assert ' & '.join([d,r'\texttt{'+p+'}',r'\texttt{'+q+'}',n,x,k])+r'\\' in tex
assert 'Total 1,210 338 872' in page12
print('PDF tags 1 to 37 and all 10 flow rows verified in both manuscripts and PDF.')
words=[v.split()[1] for v in read('data/survivors.txt').splitlines()]
assert words[172]=='AjHlGbO' and words[986:988]==['AbNhLcKgLNf','AFnlGkClHnB']
examples={4:words[986:988],6:['AFBhCGJ','AFBhCkkGJ','AFBJGCh','AFBJGMMCh'],
          8:[words[172],'bQbTTc','bbTcTQ'],11:['GOMLBFALMOC','BOLMAGCMLOF'],
          12:['AjOgBhL','AlHbGoJ']}
for k,items in examples.items():
    for w in items:
        assert w in tex and w in ja and w in pdf[k-1].get_text(),w
print('13 example strings verified, including rows 173, 987 and 988.')
