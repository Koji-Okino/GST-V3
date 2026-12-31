"""Read all signed orders in the normalized affine direction."""
from graph import ROOT
def main():
    rows=(ROOT/'data/survivors.txt').read_text('ascii').splitlines()
    assert len(rows)==48
    kept=[]
    for i,row in enumerate(rows,1):
        profile,word=row.split()
        assert profile=='110002122212122'
        a,b=word.upper().split('M')
        t=b+a
        assert all(t.count(x)==1 for x in 'AGKB')
        if t.index('G')>t.index('K'):t=t[::-1]
        if 'N' in t and 'O' in t:kept.append((i,word,t))
    assert kept==[(39,'AmBnnKgOO','AOOGKNNB'),(48,'AooGkNNbM','AOOGKNNB')]
    print('N and O both marked:',kept)
if __name__=='__main__':main()
