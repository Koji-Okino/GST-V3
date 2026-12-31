"""Check proof tables, claims and registration metadata against exact results."""
from path_pairs import *
import re

def check():
    tex=(ROOT/'paper.tex').read_text();ja=(ROOT/'PROOF_ja.md').read_text();zen=(ROOT/'ZENODO.md').read_text();d=load('results/verification.json')
    expected=[(int(a),r.get('forward_only',0),r.get('reverse_only',0),r.get('both',0),sum(r.values())) for a,r in sorted(d['by_a'].items(),key=lambda x:int(x[0]))]
    section=tex.split(r'\sect{Complete classification and direction counts}')[1].split(r'\sect{One unordered pair')[0]
    got=[tuple(map(int,m.groups())) for m in re.finditer(r'^(\d+)&(\d+)&(\d+)&(\d+)&(\d+)\\\\$',section,re.M)]
    assert got==expected
    section=ja.split('## 5.')[1].split('## 6.')[0]
    got=[tuple(map(int,m.groups())) for m in re.finditer(r'^\|(\d+)\|(\d+)\|(\d+)\|(\d+)\|(\d+)\|$',section,re.M)]
    assert got==expected
    sizes=[len(row) for row in local_table()[0]]
    section=tex.split('cardinalities')[1].split('The other eight')[0]
    got=[list(map(int,m.group(1).split('&'))) for m in re.finditer(r'^\d&([0-9&]+)(?:\\\\)?$',section,re.M)]
    assert got==[sizes[8*i:8*i+8] for i in range(8)]
    assert tex.count(r'\key{Theorem ')==2 and tex.count(r'\key{Lemma ')==2 and tex.count(r'\textbf{Figure ')==2
    for s in (tex,ja,zen):assert set(re.findall(r'10\.5281/zenodo\.(\d+)',s))=={'25149730','25149712'}
    for n in ['1,962','558','480','924','125,568','11,544','161,632','230,880']:assert n in tex and n in ja and n in zen,n
    assert 'One Fixed Background Path Pair Suffices, but No Fixed Direction Does' in tex and 'One Fixed Background Path Pair Suffices, but No Fixed Direction Does' in zen
    description=zen.split('## Description\n\n')[1].split('\n## Keywords')[0]
    assert not any(x in description.lower() for x in ['claude','chatgpt','gemini','manual','hand-written'])
    assert not any(x in tex for x in ['Claude','ChatGPT','Gemini'])
    assert 'FINAL VERSION' in tex and 'RESEARCH DRAFT' not in tex
    print('PASS both profile tables, local cardinalities, two theorems, two lemmas, two figures and one direct reference')

if __name__=='__main__':check()
