"""Check stored runs, parent outputs, document checks, the PDF and the complete manifest."""
from pathlib import Path
import hashlib,json,resource,sys,subprocess
if not __debug__:raise RuntimeError('Keep assertions enabled')
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
root=Path(__file__).resolve().parents[1]
def raw(n):return (root/n).read_bytes()
def sha(b):return hashlib.sha256(b).hexdigest()
def record(s):return json.loads(raw('results/'+s+'.json'))
def log(s):return raw('results/'+s+'.log')
commands={'local':['bash','run.sh','local'],'default':['bash','run.sh'],'full':['bash','run.sh','full']}
for name in ['direct','two_chains','position','example','bounds','masks']:
    commands[name]=['python3','-B',('parent/' if name=='masks' else '')+'validation/'+name+'.py']
for key in [*commands,'v323_local','v323_default','v323_full','v323_masks']:
    r=record(key)
    assert r['log_sha256']==sha(log(key)) and r['exit']==0 and r['seconds']>0
    assert r['limit_bytes']==27_500_000_000 and 0<r['child_peak_rss_bytes']<r['limit_bytes']
    assert not r['independent_scientific_verification']
    if key in commands:
        assert r['command']==commands[key]
        assert f"| {r['seconds']:.3f} | {r['child_peak_rss_bytes']:,} |" in raw('README.md').decode()
a,b=log('local').split(b'\n',1)
assert a==b'PASS 280 unchanged inherited files'
for key in ['default','full']:assert log(key)==a+b'\n'+log('v323_'+key)+b
assert log('masks')==log('v323_masks')
assert log('v323_local').split(b'\n',1)[-1] in log('v323_default')
p=record('pdf_check')
assert len(raw(p['filename']))==p['bytes'] and sha(raw(p['filename']))==p['sha256']
assert p['filename']=='GST_v3.24_EN.pdf' and p['pages']==p['visual_pages_checked']==11
assert hashlib.md5(raw(p['filename'])).hexdigest()==p['md5']
assert p['bookmarks']==10 and p['figures']==3 and p['references_match']==8
assert p['text_and_144dpi_render_match_build'] and len(p['links_checked_as_strings'])==10
assert p['title_keywords_author_and_doi_match'] and not p['independent_scientific_verification']
print('PASS three modes, six separate runs, prior logs, PDF digest and size')
def documents():
    return b''.join(subprocess.check_output([sys.executable,'-B','validation/'+f+'.py'],cwd=root) for f in ('document','description'))
assert documents()==log('documents')
print('PASS document output')
manifest='SHA256SUMS.txt'
rows=raw(manifest).decode().splitlines()
actual={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()}
expected={n:h for h,n in (s.split('  ',1) for s in rows)}
assert len(rows)==len(expected) and actual==set(expected)|{manifest} and manifest not in expected
assert all(sha(raw(n))==h for n,h in expected.items())
print('PASS manifest',len(rows),'digests')
if '--replay' in sys.argv:
    for key,cmd in commands.items():
        assert subprocess.check_output(cmd,cwd=root)==log(key)
        print('PASS byte replay',key,flush=True)
