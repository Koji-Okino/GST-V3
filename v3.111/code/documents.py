"""Check the two sources, deposited metadata text and rendered English paper."""
import limit
import re
from pathlib import Path
import fitz
ROOT=Path(__file__).resolve().parents[1]
def read(n):return (ROOT/n).read_text(encoding='utf-8')
def main():
    en=read('paper.tex');ja=read('PROOF_ja.md');z=read('ZENODO.md')
    doi='10.5281/zenodo.25476365'
    name='Generative Structural Theory v3.111 — Fourteen Moving Roots for Five Binary Forms of Degree Nine'
    meta,ttl,desc,kw,refs=z.strip().split('\n\n## ')
    assert meta==('Version: v3.111\nPublication date: 2026-12-22\nResource type: Preprint\nDOI: '+doi+
        '\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813')
    assert ttl=='Title\n\n'+name and name in ja and name in en
    assert desc.startswith('Description\n\n') and all(x in desc for x in ('51','fourteen','17','26','22,896','80,136','103,032'))
    assert kw.startswith('Keywords\n\n') and len(kw.split(', '))==7
    assert refs.startswith('References\n\n')
    ref=refs.splitlines()[2:]
    assert len(ref)==6 and '\n'.join(ref) in ja
    for i,line in enumerate(ref,1):
        assert line.startswith(f'{i}. Okino, K. (2026). ')
        body=line.split('. ',1)[1].replace('DOI ',r'\bref{')+'}'
        assert f'[{i}] '+body in en
    print('Zenodo metadata fields, title, seven keywords and six references agree.')
    def blocks(s,pat):
        a=[x.strip() for x in re.findall(pat,s,re.S) if r'\tag{' in x]
        assert [int(re.search(r'\\tag\{(\d+)\}',x)[1])for x in a]==list(range(1,46))
        return a
    assert blocks(en,r'\\\[(.*?)\\\]')==blocks(ja,r'\$\$(.*?)\$\$')
    en_displays=[x.strip() for x in re.findall(r'\\\[(.*?)\\\]',en,re.S)]
    ja_displays=[x.strip() for x in re.findall(r'\$\$(.*?)\$\$',ja,re.S)]
    assert en_displays==ja_displays and len(en_displays)==51
    print('All six unnumbered displays also match.')
    assert re.findall(r'^## (\d+)　',ja,re.M)==list(map(str,range(1,12)))
    print('All 45 numbered displays match exactly between the two sources.')
    pdf,=(ROOT.glob('*.pdf'))
    with fitz.open(pdf) as doc:
        assert len(doc)==26 and len(doc.get_toc())==11
        assert doc.metadata['title']==name and doc.metadata['subject']=='DOI '+doi
        assert doc.metadata['keywords']==kw.split('\n\n')[1] and doc.metadata['author']=='Koji Okino'
        links={l.get('uri') for p in doc for l in p.get_links()}
        for target in [doi,*[r.split(' DOI ')[1] for r in ref]]:
            assert 'https://doi.org/'+target in links
        for i,p in enumerate(doc):
            text=p.get_text()
            assert 'PREPRINT' in text and 'v3.111' in text and 'DRAFT' not in text
            assert '22 December 2026' in text and '\ufffd' not in text
            assert all(x[0]>30 and x[2]<p.rect.width-30 for x in p.get_text('words'))
        assert pdf.name=='GST_v3.111_EN.pdf'
        assert '\u521d\u7a3f' not in ja and 'DRAFT' not in en
        assert doc.get_toc()[0][2]==2
        assert {l.get('uri') for p in doc for l in p.get_links() if l.get('uri')} == {
            'https://orcid.org/0009-0003-9273-9813',
            *('https://doi.org/'+d for d in [doi,*[r.split(' DOI ')[1] for r in ref]])}
        # An inline reference can end a line at the right margin.
        # Each display tag in this layout occupies its own text line.
        eq=[int(m[1]) for p in doc for b in p.get_text('dict')['blocks']
            for line in b.get('lines',[]) if line['bbox'][0]>490
            if (m:=re.fullmatch(r'\((\d+)\)', ''.join(
                span['text'] for span in line['spans']).strip()))]
        assert eq==list(range(1,46)),eq
        assert all(doc.extract_font(f[0])[3] for f in {tuple(x) for p in doc for x in p.get_fonts()})
    print('PDF: 26 pages, 11 sections, 7 DOI targets and repeated headers checked.')
if __name__=='__main__':main()
