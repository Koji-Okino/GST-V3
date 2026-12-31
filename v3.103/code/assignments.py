"""Export every assignment that reaches the analytic case analysis of Section 4."""
import limit
from pathlib import Path
import sys
import h_support
import n_support

root=Path(__file__).resolve().parents[1]
def fmt(names,vals):
    return ' '.join(n+'=' + ''.join('+' if x==1 else '-' if x==-1 else '0' for x in v)
                    for n,v in zip(names,vals))
def export(which,mod):
    lines=['row\torder\tfive_marks\tsigns_at_A_G_K_B_q\tT_at_0_1_q']
    for idx,word in mod.charts(root/'data'/'survivors.txt'):
        for i in range(len(word)+1):
            seq=word[:i]+'q'+word[i:]
            for order,*data in mod.assignments(seq):
                tq,tg,tk=data[-3:]
                names='urcd' if which=='H' else 'uvs'
                signs=fmt(names,data[:-3])
                if which=='H':
                    signs=signs.replace(' d=','* d=')
                lines.append(f'{idx}\t{seq}\t{order}\t{signs}\t'+fmt('T',[(tg,tk,tq)]))
    expected=70 if which=='H' else 80
    assert len(lines)==expected+1 and len(set(lines))==len(lines)
    return ('\n'.join(lines)+'\n').encode('ascii')

if __name__=='__main__':
    assert sys.argv[1:] in ([],['--write'])
    for name,mod in [('H',h_support),('N',n_support)]:
        path=root/'results'/('assignments_'+name+'.tsv')
        raw=export(name,mod)
        if sys.argv[1:]:path.write_bytes(raw)
        assert path.read_bytes()==raw
        print(name,'assignments',raw.count(b'\n')-1,'verified byte for byte.')
