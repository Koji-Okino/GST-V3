"""Check archived inputs and replay each computation in a fresh interpreter."""
import limit
from pathlib import Path
import sys, hashlib, subprocess, os, zipfile
root=Path(__file__).resolve().parents[1]
scripts=('minors','h_support','n_support','assignments','sign_check','contrast','lifted',
         'endpoint_bound','poles','sections','section_check','lift','documents')
expected='3af8ab286a6dc6745e37e611460f229e51536cc38019dd1de24301d729c56791'
inherited=['code/limit.py','code/incidence.py','code/model.py','data/survivors.txt','data/orbits.tsv']
def hashfile(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def check_inputs(archive):
    lines=(root/'data/source_sha256.txt').read_text('ascii').splitlines()
    assert lines[0]==expected+'  GST_v3.102_distribution.zip'
    assert lines[1:]==[hashfile(root/f)+'  '+f for f in inherited]
    if archive:
        assert hashfile(archive)==expected
        with zipfile.ZipFile(archive) as z:
            for f in inherited:
                original=f.replace('data/','results/')
                assert (root/f).read_bytes()==z.read(original),f
        print('Five inherited files match the supplied v3.102 distribution.')
    else:
        print('Five inherited file digests verified against the recorded list.')
def main():
    if len(sys.argv)>2:raise SystemExit('Usage: python -B code/replay.py [PREVIOUS_ZIP]')
    check_inputs(sys.argv[1] if len(sys.argv)==2 else None)
    for name in scripts:
        cmd=[sys.executable,'-B','code/'+name+'.py']
        if name in ('h_support','n_support'):cmd.append('data/survivors.txt')
        proc=subprocess.run(cmd,stdout=subprocess.PIPE,cwd=root,check=True,
                         env={**os.environ,'PYTHONIOENCODING':'utf-8','OPENBLAS_NUM_THREADS':'1'})
        log=root/('results/'+name+'.log')
        assert proc.stdout.replace(b'\r\n',b'\n')==log.read_bytes(),name
        print(name,'OK',flush=True)
    print('All',len(scripts),'logs reproduced. Both sign tables reproduced.')
if __name__=='__main__':
    main()
