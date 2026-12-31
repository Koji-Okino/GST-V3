"""Check the release's version, objective, tables, counts and metadata."""
from pathlib import Path
import json,re
ROOT=Path(__file__).resolve().parents[1]
def check():
    tex=(ROOT/'paper.tex').read_text();ja=(ROOT/'PROOF_ja.md').read_text();zen=(ROOT/'ZENODO.md').read_text()
    for text in (tex,ja,zen):assert set(re.findall(r'10\.5281/zenodo\.(\d+)',text))=={'25155695','25149756'}
    title='Thirteen Profiles Require Two Background Changes When Record 3 Stays Matched'
    assert title in tex and title in zen and r'FINAL VERSION' in tex
    assert r'\DisableLigatures{encoding = T1, family = pcr}' in tex
    assert '15 December 2026' in tex and '2026-12-15' in zen
    assert '2026\u5e7412\u670815\u65e5' in ja
    assert 'Why the last row has cost zero' in tex
    assert r'U\subseteq\mathcal T\setminus M' in tex and r'U\subseteq\mathcal T\setminus M' in ja
    assert all(r'1{,}973' in x and r'10{,}683' in x for x in (tex,ja))
    assert tex.count(r'\key{Theorem ')==2
    for text in (tex,zen):
        assert 'complete interleaved histories' in text
        assert not any(x in text.lower() for x in ('chatgpt','claude','gemini','manual','hand-written'))
    desc=zen.split('## Description\n\n')[1].split('\n## Keywords')[0].strip();assert len(desc.split('\n\n'))==5
    assert len(re.findall(r'^- ',zen.split('## Keywords\n\n')[1].split('\n## References')[0],re.M))==6
    assert len(re.findall(r'^\d+\. ',zen.split('## References\n\n')[1],re.M))==1
    for n in ('14,768','147,520','158,203','1,318,424','1,807'):
        assert n in tex and n in zen and n in ja,n
    summary=json.loads((ROOT/'results/classification_summary.json').read_text())
    assert summary['version']=='v3.36'
    assert summary['matching_partition']==dict(unit=1045,double_three=7,other_three_or_five=920,special=1,complement=10683)
    assert summary['cost_counts']=={'-1':1052,'0':10683,'5':1,'10':314,'12':593,'22':13}
    assert summary['profile_support_witnesses']==922 and summary['certificate_bytes']==14768
    print('PASS manuscript scope, cost classes, certificate counts and Zenodo metadata',flush=True)
if __name__=='__main__':check()
