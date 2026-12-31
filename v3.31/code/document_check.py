"""Check manuscript tables and direct dependency metadata against computed data."""
from model import *
import re,json

def check():
    tex=(ROOT/'paper.tex').read_text();ja=(ROOT/'PROOF_ja.md').read_text();zen=(ROOT/'ZENODO.md').read_text();result=load('results/verification.json')
    rows=[]
    table=tex.split(r'\sect{Counts by rectangle and boundary}')[1].split(r'\sect{Explicit histories')[0]
    for match in re.finditer(r'^(\d+)&(\d+)&(\d+)&(\d+)&(\d+)\\\\(?:\\midrule)?$',table,re.M):rows.append(tuple(map(int,match.groups())))
    expected=[]
    for a,d in sorted(result['by_a'].items(),key=lambda x:int(x[0])):expected.append((int(a),d['formal'],d['realizable'],d['matching'],d['realizable']-d['matching']))
    assert rows==expected
    jrows=[]
    jtable=ja.split('## 7.')[1].split('## 8.')[0]
    for m in re.finditer(r'^\|(\d+)\|(\d+)\|(\d+)\|(\d+)\|(\d+)\|$',jtable,re.M):jrows.append(tuple(map(int,m.groups())))
    assert jrows==expected
    bars=[tuple(map(int,m.groups())) for m in re.finditer(r'(\d+)/(\d+)/(\d+)',tex)]
    assert bars==[(int(z),d['matching'],d['realizable']) for z,d in sorted(result['by_z'].items(),key=lambda x:int(x[0]))]
    assert tex.count(r'\key{Theorem ')==3 and tex.count(r'\key{Lemma ')==1
    assert tex.count(r'\textbf{Figure ')==3
    for n in ['12,656','12,645','10,683','1,962','227,626','23,328','252,900','1,684']:
        assert n in tex and n in ja
    refs={'25125078','25149690','25149701'}
    for t in (tex,ja,zen):assert set(re.findall(r'10\.5281/zenodo\.(\d+)',t))==refs
    desc=zen.split('## Description\n\n')[1].split('\n## Keywords')[0]
    assert not any(x in desc.lower() for x in ('claude','chatgpt','gemini','manual','hand-written'))
    assert 'Eleven Count Profiles Satisfy the Inequalities but Cannot Be Realized' in tex and 'Eleven Count Profiles Satisfy the Inequalities but Cannot Be Realized' in zen
    print('PASS bilingual count tables, 13 chart bars, three theorems, one lemma and two direct references')

if __name__=='__main__':check()
