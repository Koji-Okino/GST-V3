"""Regenerate the contact graph and the full multiplicity table from the word."""
import limit
from contacts import system, dirs
from local import check2, inds
from pathlib import Path
import sys

def graph():
    s=system('112222211')
    raw,peak,_=dirs(s)
    loops,_=check2(s,raw,False)
    final,_=check2(s,loops,True)
    stats=s['n'],len(s['eq']),peak,len(raw),len(loops),len(final)
    print('Coordinates, input rows, peak, rays, loops, pairs:',*stats)
    assert stats==(63,35,17589,451,183,161)
    cols=list(final.values())
    assert sorted(cols)==cols
    return s,cols,[set(inds(mask)) for mask in s['adj']]

def main():
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=True,parents=True)
    s,cols,adj=graph()
    from tables113 import analyze
    analyze(s,cols,adj,out)

if __name__=='__main__':main()
