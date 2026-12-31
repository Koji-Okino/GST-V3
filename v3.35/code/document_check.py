"""Check manuscript scope, exact counts, title and registration metadata."""
from pathlib import Path
import json,re
ROOT=Path(__file__).resolve().parents[1]
def check():
    tex=(ROOT/'paper.tex').read_text();ja=(ROOT/'PROOF_ja.md').read_text();zen=(ROOT/'ZENODO.md').read_text()
    for text in (tex,ja,zen):assert set(re.findall(r'10\.5281/zenodo\.(\d+)',text))=={'25149756','25149744'}
    title='Three Local Rewrites Are Optimal, and Every Minimizer Changes Only Record 3'
    assert title in tex and title in zen and 'FINAL VERSION' in tex and 'RESEARCH DRAFT' not in tex
    assert r'\DisableLigatures{encoding = T1, family = pcr}' in tex
    assert tex.count(r'\key{Theorem ')==2 and tex.count(r'\key{Lemma ')==1
    for token in ('(21,15,15,5,6)','(23,15,15,3,8)','(18,15,15,8,3)','(20,15,15,6,5)'):assert token in tex and token in ja
    rows=[tuple(map(int,m.groups())) for m in re.finditer(r'^(1|2|3)&(1|2|3)&(\d+)&(\d+)\\\\',tex,re.M)]
    assert rows==[(1,1,6,12),(1,2,4,16),(1,3,4,58),(2,2,15,56),(2,3,20,160),(3,3,20,130)]
    japanese=[tuple(map(int,m.groups())) for m in re.finditer(r'^\|(1|2|3)\|(1|2|3)\|(\d+)\|(\d+)\|$',ja,re.M)]
    assert japanese==rows
    desc=zen.split('## Description\n\n')[1].split('\n## Keywords')[0].strip();assert len(desc.split('\n\n'))==5
    assert not any(w in desc.lower() for w in ('claude','chatgpt','gemini','manual','hand-written'))
    assert not any(w in tex for w in ('Claude','ChatGPT','Gemini'))
    keywords=zen.split('## Keywords\n\n')[1].split('\n## References')[0];assert len(re.findall(r'^- ',keywords,re.M))==6
    refs=zen.split('## References\n\n')[1];assert len(re.findall(r'^\d+\. ',refs,re.M))==1
    for text in (tex,zen):assert 'complete interleaved histories' in text
    summary=json.loads((ROOT/'results/verification.json').read_text())
    assert summary['total_history_calls']==472443 and summary['scenario_profile_counts']==135378 and summary['optimal_profile_pair_witnesses']==5772
    assert summary['proof_bytes']==541528 and summary['optimal_certificate_bytes']==80824
    print('PASS scope, scenario table, optimal pairs, exact counts, title and registration text',flush=True)
if __name__=='__main__':check()
