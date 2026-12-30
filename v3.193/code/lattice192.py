"""Independent enumeration by intervals, followed by semigroup sum tables."""
from math import gcd
from pathlib import Path
from runpy import run_path
from collections import defaultdict,Counter
from hashlib import sha256
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))

def threshold(d):
    return (905 if d<5 else [45,45,41,38,36][d-5] if d<10 else 35)

def candidates():
    units={e:[b for b in range(e+1,905) if gcd(e,b)==1] for e in range(7,45)}
    for j in range(1,42):
        for i in range(1,41):
            k=(i+1)*(j+1)
            if k<=5:continue
            base=5+(i+j)*(i+j+1)
            u=i+1
            end=5+2*i+j*u*(2*u-1)+j*(j-1)*((u*u+1)//2)
            for e in range(max(7,j+3),min(45,threshold(i+j),base+min(i,j)*(min(i,j)+1))):
                cap={7:41,8:41,9:38,10:36}.get(e,35)
                stop=min(905,end,threshold(j),cap if k>=cap else 905)
                for h,v in [(j,2*i),(i,4*i)]:
                    if e-v>=max(j,5):stop=min(stop,base+h*(h+1))
                x,y=e-j-1,(i+1)*e-6
                first=1+max((80-i*e)//j,(i+1)*e//(x-1),min((2*e+y)//x,2*y//(2*x-3)))
                if first>=stop:continue
                for m in units[e]:
                    if m>=stop:break
                    if m<first:continue
                    q=x*m-y-6
                    r=e*m-e-m-q
                    assert q>m and r>80 and not (q+6<=2*e and 2*q+12<=3*m)
                    yield e,m,q,i,j,r,k

def independent():
    bypair=defaultdict(list)
    for c in candidates():bypair[c[:2]].append(c)
    # Count forward from every possible smaller generator pair.
    links=defaultdict(set)
    for a in range(7,45):
        for b in range(a+1,905):
            if gcd(a,b)!=1:continue
            hits=bytearray(905)
            hits[0]=1
            for step in (a,b):
                for j in range(step,905):
                    if hits[j-step]:hits[j]=1
            # Compute representable residues below ab via a precomputed list.
            offsets={v*b%a:v for v in range(a)}
            for e in range(a,45):
                if not hits[e]:continue
                for m in range(max(b,e+1),905):
                    if not hits[m] or (e,m)==(a,b) or (e,m) not in bypair:continue
                    for c in bypair[e,m]:
                        q=c[2]
                        v=offsets[q%a]
                        if v*b<=q:continue
                        A,B=(v*b-q)//a,a-v
                        if A*B>=6:links[c].add((a,b,q))
    assert min(c[-1] for group in bypair.values() for c in group)==8
    assert sum(map(len,links.values()))==76636
    allrows=sorted(x for g in bypair.values() for x in g)
    terminal=[x for x in allrows if x not in links]
    live={x[:3] for x in allrows}
    loops=0
    while True:
        remove={x[:3] for x,L in links.items() if x[:3] in live and not L<=live}
        if not remove:break
        loops+=1
        live-=remove
    closed=[x for x in allrows if x[:3] in live]
    table=(here.parent/'data'/'terminal192.tsv').read_text(encoding='ascii').splitlines()
    assert [tuple(map(int,row.split())) for row in table[1:]]==terminal
    ref=(here.parent/'results'/'search192.log').read_text(encoding='ascii').splitlines()
    counters=[]
    for row,t in zip(ref[1:4],(allrows,closed,terminal),strict=True):
        z=Counter((x[3],x[4]) for x in t)
        counters.append(z)
        digest=sha256(''.join(' '.join(map(str,x))+'\n' for x in t).encode()).hexdigest()
        assert list(map(int,row.split()[1:-1]))==[len(t),len(z),*map(max,zip(*t))]
        assert digest==row.split()[-1]
    assert [tuple(map(int,x.split())) for x in ref[6:]]==[(*ij,*(z[ij] for z in counters)) for ij in sorted(counters[0])]
    print('Forward sum tables: all three digests and 422 rows agree, 76636 arrows. Pruning rounds:',loops)
if __name__=='__main__': independent()
