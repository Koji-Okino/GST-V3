"""Check the full disjoint cover of the open cases in [1]."""
from pathlib import Path
import sys,os,math,hashlib,tempfile,subprocess,collections
src=Path(__file__).resolve().parent
sys.path.insert(0,str(src))
import limit
from minors190 import expand
root=src.parent
def verify(alt):
    p,d=(65519,1000000009) if alt else (65521,1000000007)
    print('Column and scalar tests modulo',p,'direct tests modulo',d)
    raw=(root/'data/open189.tsv').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='3756e026484f8d2f52762bc50395b3ce41ffff6b83db776eb26e78770abf2eaa'
    header,*lines=raw.decode('ascii').splitlines()
    tab=(root/'results/fifth190.tsv').read_text().splitlines()
    assert tab.pop(0).split()=='e m q i j k r test rank23 rank24 rank_scalar rank_direct'.split()
    assert len(lines)==len(tab)==17874
    jobs=collections.defaultdict(dict)
    seen=set()
    for line,row in zip(lines,tab,strict=True):
        e,m,q,i,j,k=map(int,line.split())
        assert 6<=e<=38 and e<m<=254 and m<q<=5081 and math.gcd(e,m)==1
        r=i*e+j*m
        assert i>0 and j>0 and 5<=k==(i+1)*(j+1)<=23 and q+r==e*m-e-m
        assert 24<=r<=921 and (e,m,q) not in seen
        seen.add((e,m,q))
        cells=row.split()
        assert cells[:6]==line.split() and int(cells[6])==r
        flag=cells[7]
        if flag=='D':assert r<=106
        else:assert r>60
        jobs[flag][(e,m,q,r)]=(line,tuple(map(int,cells[8:])))
    assert {f:len(v) for f,v in jobs.items()}==dict(D=346,H17=14487,H20=2444,S14=597)
    env={**os.environ,'OMP_NUM_THREADS':'4','OMP_STACKSIZE':'4M','MALLOC_ARENA_MAX':'2'}
    def run(cmd,**kw):
        return subprocess.check_output(cmd,env=env,text=True,**kw)
    for f,stages,modulus,toggle in [('direct',['D'],d,'SMALLEST'),
                                  ('columns',['H17','H20'],p,'ALTERNATE'),
                                  ('scalar',['S14'],p,'ALTERNATE')]:
        if f=='scalar':expand(p)
        cmd=[os.environ.get('CXX','g++'),'-std=c++17','-O3','-DPRIME='+str(modulus)]
        if hasattr(os,'uname') and os.uname().machine in ('x86_64','amd64') and not os.environ.get('GENERIC190'):cmd+=['-march=native']
        if alt:cmd+=['-D'+toggle]
        if not os.environ.get('SERIAL190'):cmd+=['-fopenmp']
        run(cmd+[str(src/(f+'.cpp')),'-o',f])
        for stage in stages:
            params=['24','106'] if stage=='D' else [stage[1:]]
            work=jobs[stage]
            report=run(['./'+f]+params,input=header+'\n'+''.join(row+'\n' for row,c in work.values()))
            if stage=='D':
                assert report.splitlines()[-1]==f'Modulus {d}, cases 346, rank 5 for 346, exceptions 0'
                assert all(c==(0,0,0,5) for _,c in work.values())
            else:
                done=set()
                for line in report.splitlines():
                    key=list(map(int,line.split()))
                    index=tuple(key[:4])
                    assert index in work and index not in done
                    done.add(index)
                    a,b,c,z=work[index][1]
                    if stage=='S14':assert (a,b,c,z)==(0,0,336,0) and key[4:]==[336],line
                    else:assert a*b>0 and c==z==0 and key[4:]==[a,a,b,b],line
                assert done==work.keys()
            print(stage,len(work),'full column rank',flush=True)
    print('Certified 17874 distinct triples')
def main(alt=False):
    with tempfile.TemporaryDirectory() as path:
        wd=Path.cwd()
        try:
            os.chdir(path)
            verify(alt)
        finally:os.chdir(wd)
if __name__=='__main__':main()

