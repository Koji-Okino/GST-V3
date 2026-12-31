"""Named negative controls on a temporary copy. No source file is changed."""
import limit
from pathlib import Path
import sys, tempfile, shutil, json, traceback, contextlib, io, runpy, hashlib
ROOT=Path(__file__).resolve().parents[1]

def snapshot(folder):
    return {p.relative_to(folder):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in folder.rglob('*') if p.is_file() and '__pycache__' not in p.parts
            and p.name not in ('neg122.log','SHA256SUMS.txt')}

def run(tmp):
    sys.path.insert(0,str(tmp/'code'))
    import replay, cyclic122, crosscyclic122, values122, crossvalues122
    assert replay.ROOT==tmp and cyclic122.DATA==tmp/'data'
    jobs=('cyclic122','crosscyclic122','values122','crossvalues122','example122','documents','count122')
    for name in jobs:replay.check(name,tmp)
    print('Original checks passed:',len(jobs),flush=True)
    rejected=[]
    def reject(name,fn,source,token):
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                fn()
        except AssertionError as err:
            last=traceback.extract_tb(err.__traceback__)[-1]
            assert Path(last.filename).name==source and token in (last.line or ''),(name,last)
            print(name,'rejected',flush=True)
            rejected.append(name)
            return
        raise AssertionError('Alteration accepted: '+name)
    def case(name,fn,source,token,path,change):
        f=tmp/path
        raw=f.read_bytes()
        altered=change(raw)
        assert raw!=altered
        try:
            f.write_bytes(altered)
            reject(name,fn,source,token)
        finally:
            f.write_bytes(raw)
    for kind,fn,source,weight,checksum,coverage in [
        ('cyclic122',cyclic122.run,'cyclic122.py','weight>0','any(total.values())','not assignments'),
        ('cyclic122',crosscyclic122.main,'crosscyclic122.py','v>0','any(poly.values())','sum(all('),
        ('values122',values122.run,'values122.py','t>0','any(total)','not remaining'),
        ('values122',crossvalues122.main,'crossvalues122.py','val>0','any(result)','sum(all(')]:
        for label,token in [('multiplier',checksum),('sign',weight),('duplicate index','type('),
                            ('domain','len(mask)'),('deleted leaf',coverage)]:
            def change(raw):
                data=json.loads(raw)
                leaves=data[0][-1]
                mask,cert=leaves[0]
                if label=='multiplier':cert[0][1]+=1
                if label=='sign':cert[0][1]*=-1
                if label=='duplicate index':cert[1][0]=cert[0][0]
                if label=='domain':mask[0]=99
                if label=='deleted leaf':leaves.pop()
                return json.dumps(data).encode()
            case(source+' '+label,fn,source,token,'data/'+kind+'.json',change)
    def script(name):
        return lambda:runpy.run_path(str(tmp/'code'/(name+'.py')),run_name='__main__')
    def edit(a,b):
        return lambda raw:raw.replace(a.encode(),b.encode(),1)
    for title,f,a,b,token in [
            ('shared display','PROOF_ja.md','uv-X_M','uv+X_M','D==re.findall'),
            ('surviving order','data/remaining122.json','AGkNbHMJ','AgkNbHMJ','left==load'),
            ('DOI','ZENODO.md','25530241','25530242','meta.startswith')]:
        case(title,script('documents'),'documents.py',token,f,edit(a,b))
    for job in ['count122','documents','example122']:
        case(job+' log',lambda:replay.check(job,tmp),'replay.py','out==','results/'+job+'.log',lambda r:r+b'!\n')
    # Reconstruct each finite field system once. Change the constant coefficient
    # of Y0 in memory, keeping its monic parameter polynomial and degree intact.
    import cuts122 as cu
    for k in (1,2):
        params,s,h,units,e=cu.calc(k)
        check=lambda:cu.points(k,params,[s,h,e],units)
        with contextlib.redirect_stdout(io.StringIO()):check()
        vector=cu.POINTS[k][1]
        vector[-1]+=1
        try:
            reject('V%d coordinate'%k,check,'cuts122.py','evaluate(g).is_zero')
        finally:
            vector[-1]-=1
        with contextlib.redirect_stdout(io.StringIO()):check()
    for name in jobs:replay.check(name,tmp)
    assert len(rejected)==28
    print(len(rejected),'alterations rejected at the expected assertions.')
    print('Restored checks passed:',len(jobs),'plus both finite-field systems.')

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d).resolve()/'copy'
        before=snapshot(ROOT)
        shutil.copytree(ROOT,tmp,ignore=shutil.ignore_patterns('__pycache__','neg122.log','SHA256SUMS.txt'))
        run(tmp)
        assert before==snapshot(tmp)==snapshot(ROOT)
        print('File snapshots match.')
