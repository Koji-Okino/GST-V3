"""Cross-check the deposit fields, local documents and rendered English paper."""
from rebuild import ROOT,PDF
import re
import fitz

if not __debug__:
    raise RuntimeError('Enable assertions')
def read(name):
    return (ROOT/name).read_text(encoding='utf8')
zen,tex,ja=map(read,['ZENODO.md','paper.tex','PROOF_ja.md'])
assert zen.splitlines()[:7]==['Version: v3.91','Publication date: 2026-12-20','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25384244','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall(r'^## (.*)$',zen,re.M)==['Title','Description','Keywords','References']
title,keywords,ref=[zen.split('## '+key+'\n\n')[1].splitlines()[0] for key in ('Title','Keywords','References')]
assert title in ja and title in tex and keywords in tex and ref in ja
assert ref.startswith('1. Okino, K. (2026).') and ref.endswith('DOI 10.5281/zenodo.25361330')
assert ref[3:].replace('DOI 10.5281/zenodo.25361330', r'\bref{10.5281/zenodo.25361330}') in tex
assert '10.5281/zenodo.25384244' in ja and '2026\u5e7412\u670820\u65e5' in ja
def displays(p,t):
    return [v.strip() for v in re.findall(p,t,re.S)]
a=displays(r'\\\[(.*?)\\\]',tex)
b=displays(r'\$\$(.*?)\$\$',ja)
assert len(a)==22 and a==b
tags=re.findall(r'\\tag\{(\d+)\}',tex)
assert tags==list(map(str,range(1,22)))
print('Deposit fields verified. All 22 mathematical displays agree in the two sources.')
rows=[]
for line in read('results/flow.txt').splitlines():
    p,q,n,x,k=line.split()
    d=str(sum(map(int,p[:5])))
    assert d+r' & \texttt{'+p+r'} & \texttt{'+q+'} & '+n+' & '+x+' & '+k+r'\\' in tex
    assert '| '+' | '.join([d,p,q,n,x,k])+' |' in ja
    rows.append(d+' '+line)
assert len(rows)==17
words=[w for p,w in map(str.split,read('results/survivors.txt').splitlines()) if p=='111001112212222']
assert len(words)==2 and all(w in tex and w in ja for w in words)
for i in (477,2875):
    w=read('data/survivors.txt').splitlines()[i-1].split()[1]
    assert w in tex and w in ja
for src in (tex,ja):
    assert r'1\le m_{ij}\le 5-d' in src and r'(N_R,N_L)=(5,2)' in src
    assert r'&12&12&32' in src and r'&1366&192&6&1564' in src
    assert all(s in src for s in ['6,869','3,413','3,456','1,366','2,930'])
    for line in read('results/events.txt').splitlines():
        fields=line.split()
        if fields[0]=='2875':
            assert r'\mathtt{'+fields[1]+'}&'+'&'.join(fields[2:-1]) in src
from collections import Counter
coverage=[row.split() for row in read('results/coverage.txt').splitlines()]
assert len(coverage)==1366 and all(int(r[3])==len(r)-4 for r in coverage)
assert [' '.join(r[1:3]) for r in coverage]==read('results/survivors.txt').splitlines()
zero=Counter(r[1] for r in coverage if r[3]=='0')
assert zero=={'110001123222121':52,'110002122212122':34,'111001122212212':52}
assert sum(len(r)-4 for r in coverage)==3358
assert sum(r[3]!='0' for r in coverage)==1228
assert '確定版' in ja and '初稿' not in ja
assert 'draft' not in (read('README.md')+read('REVIEW.md')+tex).lower()
assert len(re.findall(r'^\d+\. ',zen,re.M))==1
with fitz.open(ROOT/PDF) as doc:
    assert doc.metadata['title']==title and doc.metadata['author']=='Koji Okino'
    assert doc.metadata['keywords']==keywords and doc.metadata['subject']==zen.splitlines()[3].replace('DOI:', 'DOI')
    assert len(doc)==11 and len(doc.get_toc())==6
    assert [v[2] for v in doc.get_toc()]==[2,3,5,7,9,10]
    links={l['uri'] for pg in doc for l in pg.get_links() if 'uri' in l}
    assert links=={'https://doi.org/10.5281/zenodo.25384244','https://doi.org/10.5281/zenodo.25361330','https://orcid.org/0009-0003-9273-9813'}
    fonts={font[0] for page in doc for font in page.get_fonts()}
    assert all(doc.extract_font(x)[-1] for x in fonts)
    seen=[]
    for pg in doc:
        assert 'PREPRINT' in pg.get_text() and 'DRAFT' not in pg.get_text() and '20 December 2026' in pg.get_text()
        for block in pg.get_text("dict")['blocks']:
            for ln in block.get("lines",[]):
                eq=re.fullmatch(r"\((\d+)\)",''.join(s['text']for s in ln['spans']).strip())
                if eq and ln['bbox'][0]>500:
                    seen.append(eq.group(1))
    assert tags==seen,seen
    table=' '.join(doc[9].get_text().split())
    assert all(r in table for r in rows) and all(w in table for w in words)
    summary=' '.join(doc[10].get_text().split())
    for src in (tex,ja,summary,read('README.md')):
        assert all(s in src for s in ['1,228','3,358','138','coverage.txt'])
        assert all(key in src for key in zero)
    for key,num in zero.items():
        assert str(num)+' orders of '+key in summary or str(num)+' of '+key in summary
        assert key+' が'+str(num)+'語' in ja
    print('Verified the coverage summary for 1228 tested and 138 untested orders, with 3358 passing lists.')
    print('Verified all 17 comparison rows, both two-order words, 21 numbered displays,',len(doc),
          'pages,',len(doc.get_toc()),'bookmarks,',len(links),'link targets and',len(fonts),'embedded font objects.')
