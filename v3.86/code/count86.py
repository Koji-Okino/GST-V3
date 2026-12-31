"""Exhaust the two degrees. Run without arguments to compare the three records."""
from rebuild import ROOT
from real86 import search,word,passes,verdict,quartet
from profiles86 import profiles,families
from collections import Counter
from io import StringIO
import sys

def enumerate_all():
    rows,detail,words=StringIO(),StringIO(),StringIO()
    for n in (7,8):
        summary=Counter()
        colours=Counter()
        survivors=[]
        for s in families(n):
            stats,R=profiles(n,s)
            print(n,word(s),stats['D'],stats['DB'],stats['all'],len(R),file=detail)
            for m in R:
                seqs=list(search(n,m))
                assert len(seqs)==len(set(seqs))
                counts=Counter()
                for seq in seqs:
                    assert passes(seq,n,m)
                    assert seq[0]==1
                    real=Counter(map(abs,seq))
                    assert all(0<=r-real[i+1] and (r-real[i+1])%2==0 for i,r in enumerate(m))
                    flag=verdict(seq,n,m)
                    counts[flag]+=1
                    colour='-'
                    if flag=='alternation':
                        colour=quartet(seq)
                        colours[colour]+=1
                    print(n,word(m),flag,colour,*seq,file=words)
                summary.update(counts)
                print(n,word(m),len(seqs),counts['open'],file=rows)
                print(' ',word(m),len(seqs),dict(counts),file=detail)
                if counts['open']:survivors.append(m)
        print(n,'all',sum(summary.values()),dict(summary),file=detail)
        if n==7:
            assert summary=={'contact':196,'cross':20,'alternation':8}
            assert not survivors
            print('Last eight words, starting at singleton 1:',dict(colours),file=detail)
        else:
            assert summary=={'contact':8374,'square':48,'cross':4192,'open':2442}
            assert len(survivors)==6
    return {'python86.log':rows.getvalue(),'counts_detail.log':detail.getvalue(),
            'signed_words.txt':words.getvalue()}

if __name__=='__main__':
    if sys.argv[1:] not in ([],['--record']): raise SystemExit('Use no arguments or --record')
    for name,content in enumerate_all().items():
        path=ROOT/'results'/name
        data=content.encode('ascii')
        if sys.argv[1:]:path.write_bytes(data)
        if path.read_bytes()!=data:raise SystemExit('Mismatch: '+name)
        print(name,len(content.splitlines()),'lines verified')
