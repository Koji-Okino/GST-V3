"""Check the bilingual sources, printed math, direct references and registration fields."""
import limit
from hashlib import sha256
from pathlib import Path
import re

root=Path(__file__).resolve().parents[1]

def check():
    digests=(root/'data/documents.sha256').read_text('ascii').splitlines()
    assert len(digests)==4
    tex,ja=[(root/x).read_text(encoding='utf-8') for x in ('paper.tex','PROOF_ja.md')]
    for d in digests:
        digest,f=d.split('  ')
        assert sha256((root/f).read_bytes()).hexdigest()==digest,f
    tex,ja,zen=[(root/x).read_text(encoding='utf-8') for x in ('paper.tex','PROOF_ja.md','ZENODO.md')]
    begin,title,desc,keys,refs=re.split(r'\n\n## [A-Za-z]+\n\n',zen.strip())
    assert re.findall(r'^## (.*)$',zen,re.M)==['Title','Description','Keywords','References']
    assert begin.splitlines()==['Version: v3.121','Publication date: 2026-12-23','Resource type: Preprint',
        'DOI: 10.5281/zenodo.25507522','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
    assert len(desc.split('\n\n'))==3 and '46,262' in desc and '45,992' in desc and '22,996' in desc
    assert title in tex and ja.startswith('# '+title+'\n') and keys in tex and len(keys.split(', '))==7
    assert 'PREPRINT' in tex and 'DRAFT' not in tex and '23 December 2026' in tex
    assert '2026年12月23日' in ja and '確定版　和文証明' in ja and '研究初稿' not in ja
    assert all(s.count('$')%2==0 for s in ja.splitlines())
    for src in (tex,ja):
        for token in [r'45\,992',r'22\,996',r'15\,368',r'528\,816\,016',r'174\,551\,915\,642\,828\,814',
                      r'(u^3-u^2-u+3)',r'128w^6(w+2)^2','rank121.py','boundary121.py']:
            assert token in src,token
    assert len(re.findall(r'^\\sect(?:ion)?\{',tex,re.M))==7
    assert re.findall(r'^## (\d+)\u3000',ja,re.M)==list('1234567')
    def displays(src,pattern):
        rows=re.findall(pattern,src,re.S)
        assert len(rows)==66
        assert [re.findall(r'\\tag\{(\d+)\}',s) for s in rows]==[[str(j)] for j in range(1,67)]
        return [re.sub(r'\s+','',s) for s in rows]
    assert displays(tex,r'\\\[(.*?)\\\]')==displays(ja,r'\$\$(.*?)\$\$')
    assert ja.rstrip().endswith(refs) and len(refs.splitlines())==4
    for k,(r,(v,doi)) in enumerate(zip(refs.splitlines(),[('120','25507327'),('119','25507250'),('118','25492486'),('113','25476422')],strict=True),1):
        assert r.startswith(f'{k}. Okino, K. (2026). Generative Structural Theory v3.{v} \u2014 ')
        assert r.endswith(' SD Lab LLC. DOI 10.5281/zenodo.'+doi)
        label,tail=r.split('. ',1)
        bib,addr=tail.split(' DOI ')
        assert '['+label+'] '+bib+' \\bref{'+addr+'}' in tex
    import json
    records=json.loads((root/'data/three_left.json').read_text('ascii'))
    assert len(records)==18 and len(set(map(tuple,records)))==18
    for i,word,d in records:
        row=str(i)+r'&\mathtt{'+word+'}&'+d
        assert all(row in source for source in [tex,ja])
    for line in (root/'results/boundary121.log').read_text('ascii').splitlines():
        if line.startswith('Descending coefficients:'):
            assert all(','.join(line.split()[2:]) in source for source in [tex,ja])
    print('All 18 marked orders and all three boundary coefficient lists agree.')
    print('English and Japanese sources: 7 sections, 66 numbered displays match.')
    print('Registration fields, date, preprint header, four direct references and four file digests verified.')

if __name__=='__main__':check()
