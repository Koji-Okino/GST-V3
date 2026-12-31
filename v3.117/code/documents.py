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
    for token in ('five assignments in classes 74, 76, 78 and 80',
                  'five assignments in classes 75, 77, 79 and 81','the other five assignments'):
        assert token in tex,token
    for token in ('\u7b2c74\u300176\u300178\u300180\u985e\u306e5\u4ef6','\u7b2c75\u300177\u300179\u300181\u985e\u306e5\u4ef6','\u6b8b\u308b5\u4ef6\u3092\u9664\u3044\u305f'):
        assert token in ja,token
    for token in ('x_H=d+u-e<d','Z(bs)/b^2','S(bs)/b^2'):
        assert token in tex and token in ja,token
    print('Both sources agree on the five and five split, x_H for u<e and the b^2 scaling.')
    for d in digests:
        digest,f=d.split('  ')
        assert sha256((root/f).read_bytes()).hexdigest()==digest,f
    zen=(root/'ZENODO.md').read_text(encoding='utf-8')
    begin,title,desc,keys,refs=re.split(r'\n\n## [A-Za-z]+\n\n',zen.strip())
    assert re.findall(r'^## (.*)$',zen,re.M)==['Title','Description','Keywords','References']
    assert begin.splitlines()==['Version: v3.117','Publication date: 2026-12-23','Resource type: Preprint',
        'DOI: 10.5281/zenodo.25492427','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
    assert len(desc.split('\n\n'))==3 and '71,334' in desc and '15,852' in desc and '55,482' in desc
    assert title in tex and ja.startswith('# '+title+'\n') and keys in tex and len(keys.split(', '))==7
    assert 'PREPRINT' in tex and 'RESEARCH DRAFT' not in tex and '23 December 2026' in tex and '2026\u5e7412\u670823\u65e5' in ja and '\u78ba\u5b9a\u7248' in ja and '\u521d\u7a3f' not in ja
    assert len(re.findall(r'^\\sect(?:ion)?\{',tex,re.M))==8
    assert re.findall(r'^## (\d+)\u3000',ja,re.M)==list('12345678')
    def displays(src,pattern):
        rows=re.findall(pattern,src,re.S)
        assert len(rows)==62
        assert [re.findall(r'\\tag\{(\d+)\}',s) for s in rows]==[[str(j)] for j in range(1,63)]
        return [re.sub(r'\s+','',s) for s in rows]
    assert displays(tex,r'\\\[(.*?)\\\]')==displays(ja,r'\$\$(.*?)\$\$')
    assert ja.rstrip().endswith(refs) and len(refs.splitlines())==5
    for k,(r,(v,doi)) in enumerate(zip(refs.splitlines(),[('116','25492388'),('115','25476455'),
                  ('114','25476445'),('113','25476422'),('98','25416775')],strict=True),1):
        assert r.startswith(f'{k}. Okino, K. (2026). Generative Structural Theory v3.{v} \u2014 ')
        assert r.endswith(' SD Lab LLC. DOI 10.5281/zenodo.'+doi)
        label,tail=r.split('. ',1)
        bib,addr=tail.split(' DOI ')
        assert '['+label+'] '+bib+' \\bref{'+addr+'}' in tex
    print('English and Japanese sources: 8 sections, 62 numbered displays, all math strings agree.')
    print('Registration fields, date, final status, five direct references and four file digests verified.')

if __name__=='__main__':
    check()
