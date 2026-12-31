"""Check document tables, exception lists, numerical scope and registration text."""
from pathlib import Path
import json,re
from criterion import FORWARD_EXCEPTIONS,REVERSE_EXCEPTIONS,EXTRA,forced_counts

ROOT=Path(__file__).resolve().parents[1]


def description_text(zen):
    return zen.split('## Description\n\n')[1].split('\n## Keywords')[0].strip()


def check():
    tex=(ROOT/'paper.tex').read_text();ja=(ROOT/'PROOF_ja.md').read_text();zen=(ROOT/'ZENODO.md').read_text()
    for s in (tex,ja,zen):
        assert set(re.findall(r'10\.5281/zenodo\.(\d+)',s))=={'25149744','25149730'}
    for t in FORWARD_EXCEPTIONS+REVERSE_EXCEPTIONS+(EXTRA,):
        token='('+','.join(map(str,t))+')'
        assert token in tex and token in ja,token
    english=re.search(r'\$F_a\$&([0-9&]+)\\\\',tex).group(1)
    reverse=re.search(r'\$R_a\$&([0-9&]+)\\\\',tex).group(1)
    expected=[forced_counts(a) for a in range(14,27)]
    assert list(map(int,english.split('&')))==[x for x,y in expected]
    assert list(map(int,reverse.split('&')))==[y for x,y in expected]
    section=ja.split('## 6.')[1].split('## 7.')[0]
    rows=[tuple(map(int,m.groups())) for m in re.finditer(r'^\|(\d+)\|(\d+)\|(\d+)\|$',section,re.M)]
    assert rows==[(a,*forced_counts(a)) for a in range(14,27)]
    english=[tuple(map(int,m.groups())) for m in re.finditer(r'^(1|3|5)&(\d+)&(\d+)\\\\',tex,re.M)]
    section=ja.split('## 3.')[1].split('## 4.')[0]
    japanese=[tuple(map(int,m.groups())) for m in re.finditer(r'^\|(1|3|5)\|(\d+)\|(\d+)\|$',section,re.M)]
    assert english==japanese==[(1,567,489),(3,345,290),(5,190,154)]
    assert tex.count(r'\key{Theorem ')==2 and tex.count(r'\key{Lemma ')==1 and tex.count(r'\key{Corollary ')==1
    assert r'FINAL RELEASE' in tex
    assert 'This is research draft 01.' not in tex
    assert '1 + 2 + ... + 12' in description_text(zen)
    title='Two Boundary Tests and Four Exceptions Determine Every Path Direction'
    assert title in tex and title in zen
    description=zen.split('## Description\n\n')[1].split('\n## Keywords')[0].strip()
    assert len(description.split('\n\n'))==5
    assert not any(word in description.lower() for word in ('claude','chatgpt','gemini','manual','hand-written'))
    assert not any(word in tex for word in ('Claude','ChatGPT','Gemini'))
    keywords=zen.split('## Keywords\n\n')[1].split('\n## References')[0]
    assert len(re.findall(r'^- ',keywords,re.M))==6
    reference=zen.split('## References\n\n')[1]
    assert len(re.findall(r'^\d+\. ',reference,re.M))==1
    d=json.loads((ROOT/'results/verification.json').read_text())
    assert d['total_history_calls']==68403 and d['stored_examples']==37 and d['certificate_bytes']==40420
    print('PASS boundary tables, counting formulas, five exceptions, two theorems, lemma, corollary and registration text')


if __name__=='__main__':check()
