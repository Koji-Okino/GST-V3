"""Run from an extracted distribution, optionally with the preceding release ZIP."""
import limit
import sys, os, subprocess, tempfile, hashlib, zipfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
old='b00316aada44bd3e6b1f0458c58067a0e29fb4681e6c57d328757bb3d1cdc33d'
inherited=['code/limit.py','code/lifted.py','code/poles.py','code/sections.py',
           'code/section_check.py','data/survivors.txt','data/orbits.tsv']
def digest(f):
    with open(f,'rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()
def check_inputs(archive):
    content=(root/'data/source_sha256.txt').read_text('ascii').splitlines()
    assert content==[old+'  GST_v3.103_distribution.zip']+[digest(root/f)+'  '+f for f in inherited]
    if archive:
        assert digest(archive)==old
        with zipfile.ZipFile(archive) as z:
            for f in inherited:
                assert (root/f).read_bytes()==z.read(f),f
        print('Seven inherited files match the stated v3.103 release.')
    else:
        print('Seven inherited file digests match the recorded list.')
def main():
    if len(sys.argv)>2:raise SystemExit('Usage: python -B code/replay.py [PREVIOUS_ZIP]')
    check_inputs(sys.argv[1] if len(sys.argv)==2 else None)
    jobs=['f_support','sign_recheck','motion','geometry_check','lifted','poles',
          'pole_certificate','local_plane','sections','section_check','documents']
    with tempfile.TemporaryDirectory() as td:
        for item in jobs:
            args=[sys.executable,'-B','code/'+item+'.py']
            output={'f_support':'f_assignments.tsv','motion':'motion.tsv'}.get(item)
            if item=='f_support':args.append('data/survivors.txt')
            if output:args.append(str(Path(td)/output))
            proc=subprocess.run(args,cwd=root,stdout=subprocess.PIPE,check=True,
                    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONIOENCODING':'utf-8'})
            assert proc.stdout.replace(b'\r\n',b'\n')==(root/'results'/(item+'.log')).read_bytes(),item
            if output:
                assert (Path(td)/output).read_bytes()==(root/'results'/output).read_bytes(),output
            print(item,'OK',flush=True)
    print('All',len(jobs),'logs reproduced. Both TSV outputs reproduced byte for byte.')
if __name__=='__main__':main()
