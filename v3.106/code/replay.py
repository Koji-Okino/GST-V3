"""Recompute the stored tables and test logs from the archive root."""
import limit
import sys,os,hashlib,subprocess,tempfile,zipfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
old='459f617435bab0f610f882275742ef9a37dcdb7222e44925f0bbb03e71a8d88b'
inputs=['code/'+x+'.py' for x in ('limit','lifted','f_support','sign_recheck','motion','recheck','final_filter','partial_check')]
inputs+=['data/orbits.tsv','data/survivors.txt','results/f_assignments.tsv','results/motion.tsv','results/final.tsv']
def digest(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def inventory():
    return [old+'  GST_v3.105_distribution.zip']+[digest(root/p)+'  '+p for p in inputs]
def main():
    assert len(sys.argv)<=2
    assert (root/'data/source_sha256.txt').read_text('ascii').splitlines()==inventory()
    if len(sys.argv)==2:
        assert digest(sys.argv[1])==old
        with zipfile.ZipFile(sys.argv[1]) as f:
            for p in inputs:assert f.read(p)==(root/p).read_bytes(),p
        print(len(inputs),'files matched against the v3.105 distribution.')
    else:print(len(inputs),'inherited file digests verified.')
    jobs=('f_support sign_recheck motion recheck final_filter partial_check lifted pencil_check '
          'heights second transfer sparse check_conic syzygy diagonal diagonal_family '
          'diagonal_last identities four_planes bounds documents').split()
    outputs={'f_support':['f_assignments.tsv'],'motion':['motion.tsv'],'final_filter':['final.tsv'],
             'heights':['decision.tsv','remaining.tsv'],'transfer':['transfer.tsv','remaining47.tsv']}
    logs=tables=0
    with tempfile.TemporaryDirectory() as tmp:
        for job in jobs:
            cmd=[sys.executable,'-B','code/'+job+'.py']
            if job=='f_support':cmd.append('data/survivors.txt')
            names=outputs.get(job,[])
            tmpfiles=[Path(tmp)/n for n in names]
            cmd.extend(map(str,tmpfiles))
            data=subprocess.check_output(cmd,cwd=root,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONIOENCODING':'utf-8'})
            log='pencil.tsv' if job=='pencil_check' else job+'.log'
            assert data.replace(b'\r\n',b'\n')==(root/'results'/log).read_bytes(),job
            for f in tmpfiles:assert f.read_bytes()==(root/'results'/f.name).read_bytes(),f.name
            logs+=int(log.endswith('.log'))
            tables+=len(tmpfiles)+int(log.endswith('.tsv'))
            print(job,'OK',flush=True)
    assert (logs,tables)==(20,8)
    print(logs,'logs and',tables,'TSV files reproduced.')
if __name__=='__main__':main()
