"""Check the v3.106 distribution inputs and reproduce the inherited checks, six new logs and four new tables."""
import limit
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = 'GST_v3.106_distribution.zip'
SOURCE_SHA = 'ba5cadd9df233254df851f8f8578e65bc413404aaf7cd87c759edaa579303233'
INPUTS = ['code/'+s+'.py' for s in ('limit','pencil_check','heights','transfer','lifted')]
INPUTS += ['results/'+s+'.tsv' for s in ('final','remaining','remaining47')]
INPUTS += ['data/heights.json','data/transfer.json']
INPUTS += ['results/'+s for s in ('pencil.tsv','transfer.tsv','decision.tsv','lifted.log','heights.log','transfer.log')]
JOBS = {
    'pencil_check': (),
    'heights': ('decision.tsv','remaining.tsv'),
    'transfer': ('transfer.tsv','remaining47.tsv'),
    'lifted': (),
    'marks': ('marks.tsv','remaining30.tsv'),
    'linear': ('linear.tsv','remaining6.tsv'),
    'recovery': (),
    'nodes': (),
    'summary': (),
    'documents': (),
}

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def inventory():
    return [SOURCE_SHA+'  '+SOURCE]+[digest(ROOT/p)+'  '+p for p in INPUTS]

def verify_source(archive=None):
    assert (ROOT/'data/source_sha256.txt').read_text('ascii').splitlines()==inventory()
    if archive is None:
        print(len(INPUTS),'inherited file digests verified.')
        return
    assert digest(archive)==SOURCE_SHA, 'Unexpected predecessor ZIP digest'
    with zipfile.ZipFile(archive) as z:
        for p in INPUTS:
            assert z.read(p)==(ROOT/p).read_bytes(),p
    print(len(INPUTS),'files matched against the v3.106 distribution.')

def main():
    if len(sys.argv)>2:
        raise SystemExit('Usage: python -B code/replay.py ['+SOURCE+']')
    verify_source(*sys.argv[1:])
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONIOENCODING':'utf-8'}
    logs=tables=0
    with tempfile.TemporaryDirectory() as tmp:
        for job,names in JOBS.items():
            paths=[Path(tmp)/n for n in names]
            cmd=[sys.executable,'-B','code/'+job+'.py',*map(str,paths)]
            output=subprocess.check_output(cmd,cwd=ROOT,env=env)
            stored=ROOT/'results'/('pencil.tsv' if job=='pencil_check' else (job+'.log'))
            assert output.replace(b'\r\n',b'\n')==stored.read_bytes(),stored.name
            for path in paths:
                assert path.read_bytes()==(ROOT/'results'/path.name).read_bytes(),path.name
            logs+=int(job!='pencil_check')
            tables+=len(paths)+int(job=='pencil_check')
            print(job,'OK',flush=True)
    regenerated={'pencil.tsv'} | {name for names in JOBS.values() for name in names}
    assert {p.name for p in (ROOT/'results').glob('*.tsv')} == regenerated | {'final.tsv'}
    assert (logs,tables)==(9,len(regenerated))==(9,9)
    print(logs,'logs and',tables,'TSV files reproduced.')

if __name__=='__main__':
    main()
