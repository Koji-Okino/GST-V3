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
    assert begin.splitlines()==['Version: v3.119','Publication date: 2026-12-23','Resource type: Preprint',
        'DOI: 10.5281/zenodo.25507250','Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
    assert len(desc.split('\n\n'))==3 and '47,556' in desc and '46,854' in desc and '23,427' in desc
    assert title in tex and ja.startswith('# '+title+'\n') and keys in tex and len(keys.split(', '))==7
    assert 'PREPRINT' in tex and 'DRAFT' not in tex and '23 December 2026' in tex and '2026\u5e7412\u670823\u65e5' in ja and '\u78ba\u5b9a\u7248' in ja and '\u521d\u7a3f' not in ja
    assert len(re.findall(r'^\\sect(?:ion)?\{',tex,re.M))==7
    assert re.findall(r'^## (\d+)\u3000',ja,re.M)==list('1234567')
    def displays(src,pattern):
        rows=re.findall(pattern,src,re.S)
        assert len(rows)==48
        assert [re.findall(r'\\tag\{(\d+)\}',s) for s in rows]==[[str(j)] for j in range(1,49)]
        return [re.sub(r'\s+','',s) for s in rows]
    assert displays(tex,r'\\\[(.*?)\\\]')==displays(ja,r'\$\$(.*?)\$\$')
    assert ja.rstrip().endswith(refs) and len(refs.splitlines())==7
    for k,(r,(v,doi)) in enumerate(zip(refs.splitlines(),[('118','25492486'),('117','25492427'),('113','25476422'),
                  ('96','25416740'),('97','25416757'),('103','25450150'),('102','25450124')],strict=True),1):
        assert r.startswith(f'{k}. Okino, K. (2026). Generative Structural Theory v3.{v} \u2014 ')
        assert r.endswith(' SD Lab LLC. DOI 10.5281/zenodo.'+doi)
        label,tail=r.split('. ',1)
        bib,addr=tail.split(' DOI ')
        assert '['+label+'] '+bib+' \\bref{'+addr+'}' in tex
    print('English and Japanese sources: 7 sections, 48 numbered displays match.')
    print('Registration fields, date, final status, seven direct references and four file digests verified.')

if __name__=='__main__':
    check()
