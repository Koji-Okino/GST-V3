"""Check inventory and provenance. Optionally replay the local run, release checks and document comparison."""
from pathlib import Path
from argparse import ArgumentParser
import hashlib, json, resource, subprocess
if not __debug__: raise RuntimeError('Enable assertions')
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
parser=ArgumentParser(description=__doc__)
parser.add_argument('--replay',action='store_true')
args=parser.parse_args()
root=Path(__file__).resolve().parents[1]
res=root/'results'
def digest(b): return hashlib.sha256(b).hexdigest()
def log(s): return (res/(s+'.log')).read_bytes()
def record(s):return json.loads((res/(s+'.json')).read_bytes())
lines=(root/'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines()
files={k:v for v,k in (line.split('  ',1) for line in lines)}
assert len(lines)==len(files)
assert set(files)=={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()}-{'SHA256SUMS.txt'}
for k,v in files.items():
    assert digest((root/k).read_bytes())==v,k
print('PASS manifest',len(files),'entries')
pdf=record('pdf_check')
p=root/pdf['filename']
assert p.stat().st_size==pdf['bytes'] and digest(p.read_bytes())==pdf['sha256']
assert pdf['pages']==13 and pdf['references_match']==6 and pdf['visual_pages_checked']==13
print('PASS PDF digest',pdf['sha256'])
for s in ('replay','local','full','bfs','links','equality','v321_final_replay_full'):
    meta=record(s)
    assert meta['exit']==0 and meta['limit_bytes']==27500000000
    assert meta['log_sha256']==digest(log(s))
    assert not meta['independent_scientific_verification']
    if s!='v321_final_replay_full':
        a=(root/'README.md').read_text(encoding='utf-8')
        assert f"| {meta['seconds']:.3f} | {meta['child_peak_rss_bytes']:,} | {s} |" in a
a,b=log('local').split(b'\n',1)
assert log('replay')==a+b'\n'+log('v321_final_replay')+b
assert log('full')==a+b'\n'+log('v321_final_replay_full')+b
assert pdf['filename']=='GST_v3.22_EN.pdf' and pdf['bookmarks']==12
assert pdf['figures']==2 and pdf['embedded_fonts']==14
assert pdf['text_and_144dpi_render_match_build']
assert len(pdf['links_checked_as_strings'])==8
inp=record('input_check')
for name in ('local', 'replay', 'bfs'):
    assert inp['input_logs'][name]==digest(log(name))
for name,sha in inp['unchanged_files'].items():
    assert files[name]==sha
assert len(inp['unchanged_files'])==inp['unchanged_file_count']
assert sum(n.startswith('parent/') for n in inp['unchanged_files'])==238
print('PASS unchanged calculation files', len(inp['unchanged_files']))
subprocess.run(['python3','-B','validation/description.py'],cwd=root,check=True)
scan=digest((root/'data/scan.txt').read_bytes()).encode()
assert scan in log('bfs') and scan in log('local')
print('PASS measured runs, composition of default and full logs and both scan digests')
if args.replay:
    for stem in ('local','equality','links','documents'):
        cmd=record(stem)['command'] if stem!='documents' else ['python3','-B','validation/documents.py']
        actual=subprocess.check_output(cmd,cwd=root)
        assert actual==log(stem),stem
        print('PASS byte-identical replay',stem)
