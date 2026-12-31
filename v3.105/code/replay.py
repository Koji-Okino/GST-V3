"""Run from an extracted release, optionally with the preceding release ZIP."""
import limit
import sys, os, subprocess, tempfile, hashlib, zipfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
old='81ab9dd8a68cc65ffa67f0c65ad7b605e97709ece05f7ffcee88778afa28bb1e'
inherited=['code/limit.py', 'code/lifted.py', 'code/f_support.py', 'code/sign_recheck.py', 'data/survivors.txt', 'data/orbits.tsv', 'results/f_assignments.tsv']
def digest(f):
    with open(f,'rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()
def check_inputs(archive):
    content=(root/'data/source_sha256.txt').read_text('ascii').splitlines()
    assert content==[old+'  GST_v3.104_distribution.zip']+[digest(root/f)+'  '+f for f in inherited]
    if archive:
        assert digest(archive)==old
        with zipfile.ZipFile(archive) as z:
            for f in inherited:
                assert (root/f).read_bytes()==z.read(f),f
        print('Seven inherited files match the stated v3.104 release.')
    else:
        print('Seven inherited file digests match the recorded list.')
def main():
    if len(sys.argv)>2:raise SystemExit('Usage: python -B code/replay.py [PREVIOUS_ZIP]')
    check_inputs(sys.argv[1] if len(sys.argv)==2 else None)
    jobs=['f_support', 'sign_recheck', 'motion', 'recheck', 'final_filter', 'partial_check', 'conic_check', 'lifted', 'quadric', 'plane_extra', 'conjugate', 'bounds', 'documents']
    with tempfile.TemporaryDirectory() as td:
        for item in jobs:
            args=[sys.executable,'-B','code/'+item+'.py']
            output={'f_support':'f_assignments.tsv','motion':'motion.tsv','final_filter':'final.tsv'}.get(item)
            if item=='f_support':args.append('data/survivors.txt')
            if output:args.append(str(Path(td)/output))
            proc=subprocess.run(args,cwd=root,stdout=subprocess.PIPE,check=True,
                    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONIOENCODING':'utf-8'})
            assert proc.stdout.replace(b'\r\n',b'\n')==(root/'results'/(item+'.log')).read_bytes(),item
            if output:
                assert (Path(td)/output).read_bytes()==(root/'results'/output).read_bytes(),output
            print(item,'OK',flush=True)
    print('All',len(jobs),'logs reproduced. All three TSV outputs reproduced byte for byte.')
if __name__=='__main__':main()
