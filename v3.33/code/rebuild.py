"""Regenerate local tables, exact masks and constructive certificates."""
from path_pairs import *
import subprocess,tempfile

def normalized(x):return json.dumps(json.loads(json.dumps(x)),sort_keys=True)

def export_input(path):
    lines=[' '.join(map(str,w)) for w in ORDERS]+[str(len(UNIVERSAL))]
    for pair in UNIVERSAL:
        d=case(*pair);lines.append(f"{d['H']} {min(d['J'])} {max(d['J'])}")
    lines.append(' '.join(str(CAP[r]) for r in RECORDS if r!=3))
    profiles=one_change_profiles();lines.append(str(len(profiles)));lines+=[' '.join(map(str,t)) for t in profiles]
    Path(path).write_text('\n'.join(lines)+'\n')

def compare_full_supports(path):
    table=local_table()[0];expected={}
    for k,row in enumerate(table):
        for t,marks in row:expected[t]=expected.get(t,0)|(1<<k)
    sets=[];info=[];current=None
    for line in Path(path).read_text().splitlines():
        if line.startswith('CASE '):
            if current is not None:sets.append(current)
            current={};i,H,l,r,n=map(int,line.split()[1:]);info.append(dict(index=i,H=H,l=l,r=r,order_preserving_assignments=n))
        else:
            a,b,c,e,f,mask=map(int,line.split());t=(a,b,c,e,f);assert t not in current;current[t]=mask
    sets.append(current)
    assert len(sets)==20 and all(s==expected for s in sets)
    return info

def independent(output_dir=None):
    with tempfile.TemporaryDirectory(prefix='gst333_rebuild_') as temp:
        temp=Path(temp);inp=temp/'input.txt';export_input(inp)
        exe=temp/'independent';local=temp/'full_supports.txt';csv=temp/'profiles.csv'
        subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'code/independent.cpp'),'-o',str(exe)],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        log=subprocess.check_output([str(exe),str(inp),str(local),str(csv)],text=True)
        info=compare_full_supports(local)
        rows,_=enumerate_profiles()
        wanted='a,b,c,e,f,ordered_pair_mask\n'+''.join(','.join(map(str,(*t,m)))+'\n' for t,m in rows)
        assert csv.read_text()==wanted
        if output_dir:
            output_dir=Path(output_dir);(output_dir/'independent.log').write_text(log);(output_dir/'full_supports.json').write_text(json.dumps(info,indent=2)+'\n')
        else:
            assert log==(ROOT/'results/independent.log').read_text()
            assert normalized(info)==normalized(load('results/full_supports.json'))
        return info

if __name__=='__main__':independent(ROOT/'results')
