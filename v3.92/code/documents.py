"""Check metadata, displays, tables, samples and PDF structure."""
import re
from rebuild import ROOT, PDF
import fitz
if not __debug__:
    raise RuntimeError('Enable assertions')
def read(f):
    return (ROOT / f).read_text(encoding='utf-8')

doi='10.5281/zenodo.25384283'
previous='10.5281/zenodo.25384244'
orcid='0009-0003-9273-9813'
tex=read('paper.tex')
ja=read('PROOF_ja.md')
meta=read('ZENODO.md')
head,title,description,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.92','Publication date: 2026-12-20','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and ja.startswith('# '+title+'\n')
assert keywords in tex and len(keywords.split(', '))==8
assert ref.startswith('1. Okino, K. (2026). Generative Structural Theory v3.91') and '\n' not in ref
assert ref.endswith('DOI '+previous) and ref in ja
assert ref[3:].replace('DOI '+previous,r'\bref{'+previous+'}') in tex
assert all(s in description for s in ['156','1,366','1,210','open','seven quadrics'])
for s in [doi,previous,orcid,'SD Lab LLC','Koji Okino','1,366','1,210','156']:
    assert s in ja and s in tex
print('Metadata, one reference and both manuscript identifiers verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,34))
assert len(eq)==33 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
print('33 numbered displays match between the two sources.')
assert '確定版　和文証明　2026年12月20日' in ja
assert '最初の切れ目を越えた場合' in ja and '符号をもう一度反転する' in ja
assert '切れ目を越えるのが $j$ の後なら、この補正は不要' in ja
assert '以上の十二語に限られる' in ja and '両端での偏角の極限値' in ja
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==11 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,3,4,5,6,7,9,10]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid,'https://doi.org/'+doi,'https://doi.org/'+previous]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 11 pages, 8 bookmarks, 3 links and',len(fonts),'embedded fonts.')
seen=[]
for page in pdf:
    assert 'PREPRINT' in page.get_text() and '20 December 2026' in page.get_text()
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags
plain=lambda p: ' '.join(pdf[p-1].get_text().replace('ﬁ','fi').replace('ﬂ','fl').split())
assert 'crosses the initial cut before reaching' in plain(5)
assert 'flip the sign once more' in plain(5) and 'needs no correction' in plain(5)
assert 'only these twelve meet the order condition' in plain(8)
assert 'limiting angles at the endpoints' in plain(9)
print('Checked the cut rule, the twelve orders and the endpoint limits in both versions.')
flow=read('results/flow.txt').splitlines()
assert len(flow)==11
page10=' '.join(pdf[9].get_text().split())
for row in flow:
    p,q,n,x,k=row.split()
    d=str(sum(map(int,p[:5])))
    cells=[d,p,q,n,x,k]
    assert ' '.join(cells) in page10
    assert '| '+' | '.join(cells)+' |' in ja
    assert ' & '.join([d,r'\texttt{'+p+'}',r'\texttt{'+q+'}',n,x,k])+r'\\' in tex
assert 'Total 1,366 156 1,210' in page10
print('PDF tags 1 to 33 and all 11 flow rows verified in both manuscripts and PDF.')
words=read('data/survivors.txt').splitlines()
assert words[183]=='110002112121223 AjHlGoobO'
for word in [v.split()[1] for v in words if v.startswith(('111001122211222','111001112212222'))]+[
             'AjHlGoobO','AGkbiiMll','ALLmIIBKg','AFBGOMMOC','AFBGOMLLMOC']:
    assert word in tex and word in ja and any(word in page.get_text() for page in pdf),word
print('All 11 example strings verified, including input line 184.')
