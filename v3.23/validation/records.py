"""Verify shipped hashes, run records and the comparison utility."""
from pathlib import Path
import hashlib,json,resource,sys,subprocess
if not __debug__:raise RuntimeError('Keep assertions enabled')
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
root=Path(__file__).resolve().parents[1]
def raw(n):return (root/n).read_bytes()
def sha(b):return hashlib.sha256(b).hexdigest()
def record(s):return json.loads(raw('results/'+s+'.json'))
def log(s):return raw('results/'+s+'.log')
a,b=log('local').split(b'\n',1)
for key in ('local','default','full','masks','v322_full'):
    r=record(key)
    assert r['log_sha256']==sha(log(key)) and r['exit']==0
    assert r['limit_bytes']==27_500_000_000 and r['child_peak_rss_bytes']<r['limit_bytes']
    assert not r['independent_scientific_verification']
    if key!='v322_full':
        assert f"| {r['seconds']:.3f} | {r['child_peak_rss_bytes']:,} |" in raw('README.md').decode()
for key,parent in [('default','v322_replay'),('full','v322_full')]:
    assert log(key)==a+b'\n'+log(parent)+b
p=record('pdf_check')
assert len(raw(p['filename']))==p['bytes'] and sha(raw(p['filename']))==p['sha256']
assert p['filename']=='GST_v3.23_EN.pdf' and p['pages']==p['visual_pages_checked']==11
assert p['bookmarks']==10 and p['figures']==2 and p['references_match']==7
assert p['text_and_144dpi_render_match_build'] and len(p['links_checked_as_strings'])==9
assert p['title_keywords_author_and_doi_match'] and not p['independent_scientific_verification']
inp=record('input_check')
assert inp['previous_zip']['sha256']==json.loads(raw('data/parent.json'))['sha256']
assert inp['previous_inherited_files']==269 and inp['input_manifest_entries']==299
assert len(inp['unchanged_inputs'])==12 and all(sha(raw(n))==h for n,h in inp['unchanged_inputs'].items())
assert set(inp['input_logs'])=={'local','default','full'}
assert all(sha(log(n))==h for n,h in inp['input_logs'].items())
print('PASS three shell modes, masks, prior logs, input digests, PDF digest and size')
sys.path.insert(0,str(root/'code'))
from compare import census,compare
count=0
for k,r in census().items():
    for m in range(42):
        d=compare('III',k,m)
        assert d['threshold']==int(r[-1]) and d['comparison']==f'D(443) {r[-2][min(4,m)]} D(448)'
        assert d['competitor_minus_F']==9*m+17
        count+=1
for k in ('0','1'):
    for m in range(47):
        d=compare('II',k,m)
        sign='<' if m>=3 else ('>' if k=='1' and m==0 else '=')
        assert d['threshold']==3 and d['comparison']==f'D(443) {sign} D(447)'
        assert d['competitor_minus_F']==7*m+4
        count+=1
for args in [('I','0',0),('II','2',3),('III','000000000',42),('III','000000020',1),('II','0',-1)]:
    try:compare(*args)
    except ValueError:pass
    else:raise AssertionError(args)
print('PASS lookup checks',count,'and 5 invalid inputs')
manifest='SHA256SUMS.txt'
rows=raw(manifest).decode().splitlines()
actual={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()}
expected={n:h for h,n in (s.split('  ',1) for s in rows)}
assert len(rows)==len(expected) and actual==set(expected)|{manifest}
assert all(sha(raw(n))==h for n,h in expected.items())
print('PASS manifest',len(rows),'digests')
if '--replay' in sys.argv:
    for mode,arg in [('local',['local']),('default',[]),('full',['full'])]:
        assert subprocess.check_output(['bash','run.sh',*arg],cwd=root)==log(mode)
        print('PASS byte replay',mode,flush=True)

    for stem,program in [('masks','masks'),('documents','document')]:
        assert subprocess.check_output([sys.executable,'-B','validation/'+program+'.py'],cwd=root)==log(stem)
        print('PASS byte replay',stem,flush=True)
